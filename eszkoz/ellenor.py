"""3. lépés: a kész csomagok ellenőrzése és a tartalomjegyzék. Használat: ellenor.py csomag_mappa jaratok.json|- kötelező_blokkok.json|-
Hibánál 1-gyel lép ki, ekkor a közzététel elmarad."""
import collections, glob, hashlib, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__)); from kozos import *
KI, JAR, KELL = sys.argv[1:4]; hibak, figy, lista = [], [], []; veg = collections.defaultdict(list); szel = {}; ossz = collections.Counter()
for ut in sorted(glob.glob(KI + '/*.atcs')):
    nev = os.path.basename(ut)[:-5]; m, K = csomag_olvas(ut); lista.append(dict(nev=nev, meret=os.path.getsize(ut), sha256=hashlib.sha256(open(ut, 'rb').read()).hexdigest(), csempek=[[c[0], c[1]] for c in m['csempek']], lezer=m['lezer']))
    if os.path.getsize(ut) >= 2 ** 31: hibak.append(f'{nev}: 2 GiB fölött')
    for c, t in K.items():
        h = visszadelta(t['mag'], RACS + 1) * .1 + t['mag_alap'][0]
        if not (50 < h.min() and h.max() < 4900): hibak.append(f'{c}: magasság {h.min():.0f}..{h.max():.0f}')
        szel[c] = (h[0].copy(), h[-1].copy(), h[:, 0].copy(), h[:, -1].copy()); n = len(t['ut_n']); ossz['csempe'] += 1; ossz['ut_el'] += n; ossz['haz'] += len(t['haz_id']); ossz['pont'] += len(t['pont_id'])
        nv = bytes(t['nevek']).decode().split('\n')
        if nv[0] or max([int(t[k].max()) for k in ('ut_nev', 'ut_ref', 'pont_nev') if len(t[k])] or [0]) >= len(nv): hibak.append(f'{c}: hibás névlista')
        if not n: continue
        N = t['ut_n'].astype(int); v = np.cumsum(N); k = v - N; y = t['ut_mag'] / 20; dx, dy = t['ut_dx'].astype(float), t['ut_dy'].astype(float)
        if v[-1] != len(y) or len(dx) != v[-1] - n: hibak.append(f'{c}: hibás tömbhossz'); continue
        el = np.repeat(np.arange(n), N); tx = np.zeros(len(y)); ty = np.zeros(len(y)); nemk = np.ones(len(y), bool); nemk[k] = False; tx[nemk], ty[nemk] = dx, dy
        for q, s0 in ((tx, t['ut_x']), (ty, t['ut_y'])): q[:] = np.cumsum(q); q -= np.repeat(q[k], N) - np.repeat(s0, N)
        M1 = float(meter((c[1] + .5) * CS)); g = M1 * CS / RACS; i = np.clip(tx / CS * RACS, 0, RACS - .001); j = np.clip(ty / CS * RACS, 0, RACS - .001); a, b = i.astype(int), j.astype(int); f, e = i - a, j - b
        te = (h[b, a] * (1 - f) + h[b, a + 1] * f) * (1 - e) + (h[b + 1, a] * (1 - f) + h[b + 1, a + 1] * f) * e; hd = np.repeat((t['ut_jel'] & 0b11100) > 0, N); auto = np.repeat(t['ut_oszt'] < 9, N); d = np.abs(y - te); q = auto & ~hd; ossz['utpont'] += int(q.sum()); ossz['lebeg3m'] += int((d[q] > 3).sum())
        for kk, p in ((t['ut_kezd'], k), (t['ut_veg'], v - 1)):
            for z, pp in zip(kk.tolist(), p.tolist()): veg[z].append((c, round(float(y[pp]), 2)))
for (x, y), (f, a, b, j) in szel.items():
    for sz, r, i in (((x, y + 1), a, 0), ((x + 1, y), j, 2)):
        if sz in szel: d = float(np.abs(szel[sz][i] - r).max()); ossz['varrat'] += 1; d > .25 and figy.append(f'csempevarrat {(x, y)}-{sz}: {d:.2f} m')
elt = [max(h for _, h in L) - min(h for _, h in L) for L in veg.values() if len(L) > 1]; hat = [z for z, L in veg.items() if z < 0 and len(L) == 1]
belso = 0
for z in hat:
    X, Y = divmod(-z, 1 << 30); sz = {(X // CS, Y // CS), ((X - 1) // CS, Y // CS), (X // CS, (Y - 1) // CS), ((X - 1) // CS, (Y - 1) // CS)}; belso += len(sz & set(szel)) >= 2 and all(s in szel for s in sz if s != None)
ossz['csomopont_max_elteres_cm'] = round(max(elt, default=0) * 100); ossz['elvarratlan_hatarpont'] = belso
if max(elt, default=0) > .5: figy.append(f'csomóponti magasságeltérés {max(elt):.2f} m')
if max(elt, default=0) > 3: hibak.append('csomóponti magasságeltérés 3 m fölött')
if belso: hibak.append(f'{belso} útvég nem folytatódik a szomszéd csempében')
if ossz['utpont'] and ossz['lebeg3m'] / ossz['utpont'] > .01: hibak.append('az útpontok több mint 1%-a 3 m-nél messzebb van a tereptől')
if KELL != '-': hi = {f'{a}_{b}' for a, b in json.load(open(KELL))} - {l['nev'] for l in lista}; hi and hibak.append(f'hiányzó blokkok: {sorted(hi)}')
j = json.load(open(JAR)) if JAR != '-' else []
json.dump(dict(formatum='ATK1/ATCS', valtozat=1, racs=RACS, felszin=FELSZIN, csempe_bit=VB - ZC, vilag_bit=VB, forras='© OpenStreetMap contributors (ODbL 1.0); © BEV, ALS-Höhenraster (CC BY 4.0); Copernicus DEM GLO-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved', csomagok=lista, jaratok=len(j)), open(KI + '/tartalom.json', 'w'), ensure_ascii=False)
print('összesítés', dict(ossz), '| csomag', len(lista), '| MB', round(sum(l['meret'] for l in lista) / 1e6, 1)); print('figyelmeztetés', len(figy), *figy[:12], sep='\n  ')
if hibak: print('HIBA', len(hibak), *hibak[:30], sep='\n  '); sys.exit(1)
print('RENDBEN')
