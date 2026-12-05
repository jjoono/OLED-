#!/usr/bin/env python3
"""Decode J.A. Woollam CompleteEASE .SE ellipsometry files.

The file is a big-endian binary stream XOR-obfuscated with the repeating
4-byte key 3E 4B 34 4E.  After un-XOR the layout is:

  uint16 0, pstr         header text (pstr = uint16 length + chars) (EllipsometerType, CompleteEASE version, ...)
  int32  ellipsometer type, int32 (=1), int32 nWvl, int32 nAngle
  float32[nWvl]          wavelengths in Angstrom
  float32[nAngle]        angles of incidence in degree
  float32[nAngle][nWvl][8]  per point: Psi, sigma(Psi), Delta, sigma(Delta),
                            Intensity, 1.0, %Depolarization, 1.0
                            (Delta is stored 0..360; CompleteEASE displays -90..270)
  trailer                int32 n, n x (pstr name, int32, pstr format),
                         then the n float32 values (alignment log),
                         4 trailing bytes of unknown meaning (probably a checksum)

Usage:  se_decode.py file.SE [more.SE ...] [-o outdir]
Writes <name>.csv (long table) per file; with openpyxl installed also <name>.xlsx.
"""
import struct, sys, os, csv
import numpy as np

KEY = bytes([0x3E, 0x4B, 0x34, 0x4E])
FIELDS = ["Psi", "sigPsi", "Delta", "sigDelta", "Intensity", "flag1", "Depol_pct", "flag2"]


def unxor(raw):
    a = np.frombuffer(raw, np.uint8)
    return (a ^ np.resize(np.frombuffer(KEY, np.uint8), a.size)).tobytes()


def decode(path):
    b = unxor(open(path, "rb").read())
    p = 0
    (L,) = struct.unpack_from(">i", b, p); p += 4
    header = b[p:p + L].decode("latin-1").rstrip("\0"); p += L
    etype, one, nw, na = struct.unpack_from(">4i", b, p); p += 16
    wl = np.frombuffer(b, ">f4", nw, p) / 10.0; p += 4 * nw
    ang = np.frombuffer(b, ">f4", na, p).astype(float); p += 4 * na
    data = np.frombuffer(b, ">f4", na * nw * 8, p).reshape(na, nw, 8).astype(float)
    p += 4 * na * nw * 8
    # trailer: named alignment values
    extra, names = {}, []
    try:
        (n,) = struct.unpack_from(">i", b, p); q = p + 4
        for _ in range(n):
            (l,) = struct.unpack_from(">H", b, q); q += 2
            names.append(b[q:q + l].decode("latin-1").rstrip("\0")); q += l
            q += 4
            (l,) = struct.unpack_from(">H", b, q); q += 2 + l
        tail = b[q:]
        # 4 zero bytes, then n x (4 zero bytes, float32 value), 2 zero bytes, 4 unknown bytes
        vals = [struct.unpack_from(">f", tail, o)[0] for o in range(8, 8 + 8 * n, 8)]
        extra = dict(zip(names, vals))
        extra["_trailing_bytes"] = tail[-4:].hex()
    except Exception as e:  # trailer layout is only partly understood
        extra = {"_error": str(e)}
    hdr = dict(kv.split("=", 1) for kv in header.split(", ") if "=" in kv)
    return dict(header=header, hdr=hdr, etype=etype, wl=wl.astype(float), ang=ang,
                data=data, extra=extra)


def derived(d):
    psi = np.radians(d["data"][..., 0]); dl = np.radians(d["data"][..., 2])
    N = np.cos(2 * psi); C = np.sin(2 * psi) * np.cos(dl); S = np.sin(2 * psi) * np.sin(dl)
    rho = np.tan(psi) * np.exp(1j * dl)
    return N, C, S, rho


def write_csv(d, out):
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["# " + d["header"]])
        w.writerow(["# " + ", ".join(f"{k}={v}" for k, v in d["extra"].items())])
        w.writerow(["Wavelength_nm", "Angle_deg"] + FIELDS)
        for j, a in enumerate(d["ang"]):
            for i, x in enumerate(d["wl"]):
                w.writerow([f"{x:.4f}", f"{a:.2f}"] + [f"{v:.6g}" for v in d["data"][j, i]])


def write_xlsx(d, out):
    import openpyxl
    wb = openpyxl.Workbook(); ws = wb.active; ws.title = "info"
    for k, v in list(d["hdr"].items()) + list(d["extra"].items()):
        ws.append([k, v])
    for fi, name in enumerate(FIELDS):
        if name.startswith("flag"):
            continue
        s = wb.create_sheet(name)
        s.append(["Wavelength_nm"] + [f"{a:g} deg" for a in d["ang"]])
        for i, x in enumerate(d["wl"]):
            s.append([float(x)] + [float(v) for v in d["data"][:, i, fi]])
    wb.save(out)


if __name__ == "__main__":
    args = sys.argv[1:]
    outdir = "."
    if "-o" in args:
        i = args.index("-o"); outdir = args[i + 1]; del args[i:i + 2]
    os.makedirs(outdir, exist_ok=True)
    for path in args:
        d = decode(path)
        base = os.path.join(outdir, os.path.splitext(os.path.basename(path))[0])
        write_csv(d, base + ".csv")
        try:
            write_xlsx(d, base + ".xlsx")
        except ImportError:
            pass
        print(f"{path}: {d['header']}")
        print(f"   {len(d['wl'])} wavelengths {d['wl'][0]:.1f}-{d['wl'][-1]:.1f} nm, angles {d['ang'].tolist()}")
        print(f"   {d['extra']}")
