"""Ellenőrző kép a csempékből (felülnézet, domborzati árnyékkal). Használat: kep.py ki.png csomag.atcs x0,y0,x1,y1 [kivágás u0,v0,u1,v1 csempeegységben]"""
import os, sys
import numpy as np
from PIL import Image, ImageDraw
sys.path.insert(0, os.path.dirname(__file__)); from kozos import *
m, K = csomag_olvas(sys.argv[2]); x0, y0, x1, y1 = map(int, sys.argv[3].split(',')); R = [float(v) for v in sys.argv[4].split(',')] if len(sys.argv) > 4 else [0, 0, x1 - x0 + 1, y1 - y0 + 1]
NY = 1600 / (R[2] - R[0]); W, HH = 1600, int(NY * (R[3] - R[1])); P = np.full((256, 3), 200, np.uint8)
for k, v in {1: (196, 205, 170), 2: (222, 214, 204), 3: (214, 205, 214), 4: (226, 218, 176), 5: (190, 214, 150), 6: (176, 196, 140), 7: (170, 210, 140), 8: (186, 206, 130), 9: (200, 200, 120), 10: (170, 196, 160), 11: (190, 180, 165), 12: (160, 184, 130), 13: (110, 150, 95), 14: (90, 130, 90), 15: (130, 165, 100), 16: (150, 190, 170), 17: (175, 172, 168), 18: (195, 190, 184), 19: (235, 220, 170), 20: (225, 240, 248), 21: (190, 190, 190), 22: (120, 170, 215)}.items(): P[k] = v
im = Image.new('RGB', (W, HH)); d = ImageDraw.Draw(im); sz = lambda q: ((q[0] - R[0]) * NY, (q[1] - R[1]) * NY)
def sorok(t, e, n):
    i = j = 0
    for s in range(len(t[n + '_n'])):
        k = int(t[n + '_n'][s]); a = np.zeros((k, 2)); a[1:, 0] = np.cumsum(t[n + '_dx'][j:j + k - 1]); a[1:, 1] = np.cumsum(t[n + '_dy'][j:j + k - 1]); j += k - 1; yield [sz((e[0] + (t[n + '_x'][s] + p) / CS, e[1] + (t[n + '_y'][s] + q) / CS)) for p, q in a]
CC = [(x, y) for x in range(x0, x1 + 1) for y in range(y0, y1 + 1) if (x, y) in K]
for c in CC:
    t = K[c]; e = (c[0] - x0, c[1] - y0); f = P[t['felszin'].reshape(FELSZIN, FELSZIN)].astype(float); h = visszadelta(t['mag'], RACS + 1) * .1; gy, gx = np.gradient(h, 10.4); a = np.clip(1 + .55 * (-gx - gy) / np.sqrt(1 + gx ** 2 + gy ** 2), .45, 1.35); a = np.repeat(np.repeat(a[:-1, :-1], 2, 0), 2, 1)
    q = Image.fromarray((f * a[..., None]).clip(0, 255).astype(np.uint8)); p0, p1 = sz(e), sz((e[0] + 1, e[1] + 1)); im.paste(q.resize((int(round(p1[0])) - int(round(p0[0])), int(round(p1[1])) - int(round(p0[1]))), Image.BILINEAR), (int(round(p0[0])), int(round(p0[1]))))
mpp = float(meter((y0 + .5) * CS)) * CS / NY
for c in CC:
    t = K[c]; e = (c[0] - x0, c[1] - y0)
    for l, k in zip(sorok(t, e, 'von'), t['von_fajta']): d.line(l, fill=(60, 60, 60) if k < 6 else (70, 130, 200) if k < 10 else (150, 120, 90) if k < 16 else (160, 90, 160), width=2 if k < 6 else 1)
    for l in sorok(t, e, 'gy'): len(l) > 2 and d.polygon(l, fill=(150, 110, 95))
    SZ = [(230, 110, 130), (240, 140, 90), (250, 190, 90), (250, 220, 120), (255, 245, 160), (255, 255, 255), (255, 255, 255), (235, 235, 235), (245, 245, 245), (225, 225, 240), (170, 130, 80), (255, 255, 255)]
    for l, o, b, z in sorted(zip(sorok(t, e, 'ut'), t['ut_oszt'], t['ut_szel'], t['ut_jel']), key=lambda q: -q[1]): d.line(l, fill=(90, 90, 200) if z & 8 else (40, 40, 40) if z & 4 else SZ[o], width=max(1, int(round(b / 10 / mpp))))
    for x, y, f in zip(t['pont_x'], t['pont_y'], t['pont_fajta']):
        if f in (1, 2, 7): u, v = sz((e[0] + x / CS, e[1] + y / CS)); r = 4; d.ellipse((u - r, v - r, u + r, v + r), fill={1: (20, 90, 220), 2: (230, 40, 40), 7: (200, 0, 200)}[f])
im.save(sys.argv[1]); print(W, HH, 'm/képpont', round(mpp, 2))
