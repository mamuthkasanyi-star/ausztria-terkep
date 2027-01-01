"""Közös rács, koordináták és a csempefájl formátuma.

Koordináta: web-mercator, egész egységben; a világ 2^29 egység széles (Ausztriában kb. 5 cm/egység), X keletre, Y délre nő.
Csempe: z12 (2^17 egység, kb. 6,7 km). Blokk: z9 (8 x 8 csempe), ez egy letölthető csomag."""
import json, math, struct
import numpy as np, zstandard
VB, ZC, ZB = 29, 12, 9
VILAG, CS, BL = 1 << VB, 1 << (VB - ZC), 1 << (VB - ZB)
RACS, FELSZIN = 640, 1280                              # magasságrács osztása, felszínrács cellaszáma egy csempén

def egyseg(lon, lat):
    lon, lat = np.asarray(lon, float), np.asarray(lat, float)
    return (lon + 180) / 360 * VILAG, (1 - np.arcsinh(np.tan(np.radians(lat))) / math.pi) / 2 * VILAG
def fok(x, y):
    return np.asarray(x, float) / VILAG * 360 - 180, np.degrees(np.arctan(np.sinh(math.pi * (1 - 2 * np.asarray(y, float) / VILAG))))
def meter(y):
    """Egy egység hossza méterben az adott Y-nál."""
    return 40075016.686 / VILAG * np.cos(np.radians(fok(0, y)[1]))

# ---- csempe: nevesített tömbök egymás után (kis végű), az egész zstd-vel tömörítve
TIP = {'u1': 0, 'i1': 1, 'u2': 2, 'i2': 3, 'u4': 4, 'i4': 5, 'f4': 6, 'i8': 7}
def becsomagol(t):
    fej, adat = [], b''
    for nev, a in t.items():
        a = np.frombuffer(a, np.uint8) if isinstance(a, bytes) else np.ascontiguousarray(a); k = a.dtype.newbyteorder('<')
        adat += b'\0' * (-len(adat) % 8); fej.append(struct.pack('<12sIII', nev.encode(), TIP[k.str[1:]], a.size, len(adat))); adat += a.astype(k).tobytes()
    return b'ATK1' + struct.pack('<I', len(fej)) + b''.join(fej) + adat
def kicsomagol(b):
    assert b[:4] == b'ATK1'; n = struct.unpack_from('<I', b, 4)[0]; k0 = 8 + 24 * n; inv = {v: k for k, v in TIP.items()}; ki = {}
    for i in range(n):
        nev, t, db, o = struct.unpack_from('<12sIII', b, 8 + 24 * i); ki[nev.rstrip(b'\0').decode()] = np.frombuffer(b, '<' + inv[t], db, k0 + o)
    return ki
def deltaz(h):
    """2D különbség (mod 2^16), alsó és felső bájtok külön: így tömörödik jól a magasságrács."""
    d = h.astype(np.int64); d = np.diff(d, axis=0, prepend=0); d = np.diff(d, axis=1, prepend=0); d = (((d << 1) ^ (d >> 63)) & 0xffff).astype(np.uint16)
    return np.concatenate([(d & 255).astype(np.uint8).ravel(), (d >> 8).astype(np.uint8).ravel()])
def visszadelta(b, n):
    k = n * n; d = b[:k].astype(np.int64) | (b[k:].astype(np.int64) << 8); d = (d >> 1) ^ -(d & 1)
    return (np.cumsum(np.cumsum(d.reshape(n, n), 1), 0) & 0xffff).astype(np.uint16)

# ---- csomag: fejléc (JSON), utána a tömörített csempék; a játék csak a kért csempét olvassa be
def csomag_ir(ut, csempek, meta):
    z = zstandard.ZstdCompressor(level=19); L, adat = [], []; o = 0
    for (x, y), nyers in sorted(csempek.items()): c = z.compress(nyers); L.append([x, y, o, len(c), len(nyers)]); adat.append(c); o += len(c)
    j = json.dumps(dict(meta, csempek=L), ensure_ascii=False, separators=(',', ':')).encode()
    with open(ut, 'wb') as f: f.write(b'ATCS' + struct.pack('<I', len(j)) + j); [f.write(c) for c in adat]
def csomag_olvas(ut):
    f = open(ut, 'rb'); assert f.read(4) == b'ATCS'; n = struct.unpack('<I', f.read(4))[0]; m = json.loads(f.read(n)); k0 = 8 + n; ki = {}
    for x, y, o, c, u in m['csempek']: f.seek(k0 + o); ki[x, y] = kicsomagol(zstandard.ZstdDecompressor().decompress(f.read(c), u))
    return m, ki
