"""Minimal NIfTI-1 reader (numpy only; no extra software installed)."""
import gzip, struct, numpy as np

DT = {2: np.uint8, 4: np.int16, 8: np.int32, 16: np.float32, 64: np.float64,
      256: np.int8, 512: np.uint16, 768: np.uint32}

def load(path):
    raw = gzip.open(path).read() if str(path).endswith('.gz') else open(path, 'rb').read()
    e = '<' if struct.unpack('<i', raw[:4])[0] == 348 else '>'
    dim = struct.unpack(e + '8h', raw[40:56])
    dtype = struct.unpack(e + 'h', raw[70:72])[0]
    pixdim = struct.unpack(e + '8f', raw[76:108])
    vox_offset = int(struct.unpack(e + 'f', raw[108:112])[0])
    slope, inter = struct.unpack(e + '2f', raw[112:120])
    qform, sform = struct.unpack(e + '2h', raw[252:256])
    srow = np.array(struct.unpack(e + '12f', raw[280:328])).reshape(3, 4)
    aff = np.vstack([srow, [0, 0, 0, 1]])
    shape = tuple(dim[1:1 + dim[0]])
    n = int(np.prod(shape))
    arr = np.frombuffer(raw, dtype=np.dtype(DT[dtype]).newbyteorder(e), count=n, offset=vox_offset)
    arr = arr.reshape(shape, order='F').astype(np.float32)
    if slope not in (0.0, 1.0) or inter != 0.0:
        arr = arr * (slope if slope else 1) + inter
    return arr, aff, dict(dim=dim, dtype=dtype, pixdim=pixdim, qform=qform, sform=sform)

def save(arr, aff, path, intent_name=b''):
    """Write NIfTI-1 (.nii.gz) float32, qform/sform=1 (scanner), RAS affine."""
    import gzip, struct, numpy as np
    arr = np.asarray(arr, np.float32)
    hdr = bytearray(352)
    struct.pack_into('<i', hdr, 0, 348)
    dim = [arr.ndim] + list(arr.shape) + [1] * (7 - arr.ndim)
    struct.pack_into('<8h', hdr, 40, *dim)
    struct.pack_into('<h', hdr, 70, 16); struct.pack_into('<h', hdr, 72, 32)
    pix = [1.0] + [float(np.linalg.norm(aff[:3, i])) for i in range(3)] + [1, 1, 1, 1]
    struct.pack_into('<8f', hdr, 76, *pix)
    struct.pack_into('<f', hdr, 108, 352.0)
    struct.pack_into('<2f', hdr, 112, 1.0, 0.0)
    hdr[123] = 2  # xyzt_units: mm
    struct.pack_into('<2h', hdr, 252, 1, 1)
    # quaternion for diagonal positive affine (identity rotation)
    struct.pack_into('<6f', hdr, 256, 0, 0, 0, *aff[:3, 3])
    struct.pack_into('<12f', hdr, 280, *aff[:3, :4].ravel())
    hdr[344:348] = b'n+1\x00'
    with gzip.open(path, 'wb', compresslevel=4) as f:
        f.write(bytes(hdr)); f.write(arr.tobytes(order='F'))
