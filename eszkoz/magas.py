"""Terepmagasság: 1 m-es lézeres modell (© BEV, ALS-Höhenraster, CC BY 4.0) 4 m-es áttekintő szintjéről,
a lefedetlen részen (határon túl) Copernicus DEM GLO-30, a lézeres adathoz igazítva."""
import math, os, time
import numpy as np, rasterio
from rasterio.warp import transform
from rasterio.windows import Window
from scipy import ndimage as nd
from kozos import CS, RACS, fok
RAD = 64                                               # ennyi cellán (kb. 650 m) belül simul a Copernicus-rész a lézereshez
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR', CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif', GDAL_HTTP_MULTIRANGE='YES', GDAL_HTTP_MERGE_CONSECUTIVE_RANGES='YES', GDAL_HTTP_MAX_RETRY='6', GDAL_HTTP_RETRY_DELAY='2', GDAL_HTTP_TIMEOUT='60')
U = '/vsicurl/https://data.bev.gv.at/download/ALS/{0}/20240915/ALS_{0}_CRS3035RES50000mN{1}E{2}.tif'
LAPOK = {(2550, 4650), *((2600, e) for e in range(4300, 4751, 50)), *((2650, e) for e in range(4250, 4801, 50)), *((2700, e) for e in range(4250, 4801, 50)), *((2750, e) for e in range(4500, 4851, 50)), *((2800, e) for e in range(4500, 4801, 50)), *((2850, e) for e in range(4600, 4801, 50))}
COP = '/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_N{0:02d}_00_E{1:03d}_00_DEM/Copernicus_DSM_COG_10_N{0:02d}_00_E{1:03d}_00_DEM.tif'
def probal(f):
    for i in range(4):
        try: return f()
        except rasterio.errors.RasterioIOError:
            if i == 3: raise
            time.sleep(5 * (i + 1))
def bilin(M, u, v):
    u = np.clip(u, 0, M.shape[1] - 1.001); v = np.clip(v, 0, M.shape[0] - 1.001); i, j = u.astype(int), v.astype(int); f, g = (u - i).astype(np.float32), (v - j).astype(np.float32)
    return (M[j, i] * (1 - f) + M[j, i + 1] * f) * (1 - g) + (M[j + 1, i] * (1 - f) + M[j + 1, i + 1] * f) * g
class Magas:
    """Egy terület (egységben megadott téglalap) magasságai memóriában; __call__(x, y) egység -> méter."""
    def __init__(s, x0, y0, x1, y1):
        k = np.linspace(0, 1, 9); gx, gy = np.meshgrid(x0 + (x1 - x0) * k, y0 + (y1 - y0) * k); lo, la = fok(gx.ravel(), gy.ravel()); e, n = map(np.array, transform('EPSG:4326', 'EPSG:3035', lo, la)); R = 60
        s.lapok = []; s.cop = []; s.tar = {}; e0, e1, n0, n1 = e.min() - R, e.max() + R, n.min() - R, n.max() + R
        for (N, E) in sorted(LAPOK):
            if E * 1000 > e1 or E * 1000 + 50000 < e0 or N * 1000 > n1 or N * 1000 + 50000 < n0: continue
            def olvas():
                with rasterio.open(U.format('DTM', N * 1000, E * 1000), overview_level=1) as d:
                    t = d.transform; i0, i1 = max(0, int((e0 - t.c) / t.a)), min(d.width, int((e1 - t.c) / t.a) + 2); j0, j1 = max(0, int((n1 - t.f) / t.e)), min(d.height, int((n0 - t.f) / t.e) + 2)
                    if i1 - i0 < 2 or j1 - j0 < 2: return None
                    M = d.read(1, window=Window(i0, j0, i1 - i0, j1 - j0)).astype(np.float32); M[(M < -500) | (M > 5000)] = np.nan; return (E * 1000, N * 1000, t.c + i0 * t.a, t.f + j0 * t.e, t.a, t.e, M)
            l = probal(olvas); l and s.lapok.append(l)
        lo, la = fok(np.array([x0, x1]), np.array([y1, y0])); s.fk = (lo, la)
    def _cop(s, lo, la):
        if not s.cop:
            (a, b), (c, d_) = s.fk
            for L in range(math.floor(c - .01), math.floor(d_ + .01) + 1):
                for O in range(math.floor(a - .01), math.floor(b + .01) + 1):
                    def olvas():
                        with rasterio.open(COP.format(L, O)) as d: return (L, O, d.transform, d.read(1).astype(np.float32))
                    s.cop.append(probal(olvas))
        ki = np.zeros(len(lo), np.float32)
        for L, O, t, M in s.cop:
            m = (np.floor(la) == L) & (np.floor(lo) == O); ki[m] = bilin(M, (lo[m] - t.c) / t.a - .5, (la[m] - t.f) / t.e - .5)
        return ki
    def lezer(s, lo, la):
        e, n = map(np.array, transform('EPSG:4326', 'EPSG:3035', lo, la)); ki = np.full(len(lo), np.nan, np.float32)
        for E, N, c, f, a, b, M in s.lapok:
            m = (e >= E) & (e < E + 50000) & (n >= N) & (n < N + 50000) & np.isnan(ki) & (e >= c) & (e <= c + a * M.shape[1]) & (n <= f) & (n >= f + b * M.shape[0])
            if m.any(): ki[m] = bilin(M, (e[m] - c) / a - .5, (n[m] - f) / b - .5)
        return ki
    def __call__(s, x, y):
        """Magasság tetszőleges pontokon; lézeres adat híján a csempe (igazított) magasságrácsából."""
        x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel(); h = s.lezer(*fok(x, y)); m = np.flatnonzero(np.isnan(h)); cx, cy = (x // CS).astype(int), (y // CS).astype(int)
        for c in {(int(a), int(b)) for a, b in zip(cx[m], cy[m])}:
            q = m[(cx[m] == c[0]) & (cy[m] == c[1])]; h[q] = bilin(s.csempe(c)[0], (x[q] - c[0] * CS) / CS * RACS, (y[q] - c[1] * CS) / CS * RACS)
        return h
    def csempe(s, c):
        """Egy csempe magasságrácsa és a lézeres lefedettsége. A Copernicus-rész eltolása csak a RAD cellán belüli lézeres adattól függ, ezért a szomszéd csempék széle mindig azonos."""
        if c in s.tar: return s.tar[c]
        P = 2 * RAD; r = np.arange(-P, RACS + 1 + P) * (CS / RACS); gx, gy = np.meshgrid(c[0] * CS + r, c[1] * CS + r); be = slice(P, -P); lo, la = fok(gx.ravel(), gy.ravel()); h = s.lezer(lo, la).reshape(gx.shape); m = np.isnan(h); lef = 1 - m[be, be].mean()
        if m[be, be].any():
            k = s._cop(lo, la).reshape(gx.shape); w = (~m).astype(np.float64); d = np.where(m, 0, h - k).astype(np.float64)
            g = lambda q, sz, t: nd.gaussian_filter(q, sz, truncate=t, mode='constant'); w2 = g(w, 16, 4); el = (g(d, 3, 4) + .01 * g(d, 16, 4)) / np.maximum(g(w, 3, 4) + .01 * w2, 1e-9); h = np.where(m, k + el * np.clip(2 * w2, 0, 1), h)
        s.tar[c] = h[be, be], lef; return s.tar[c]
