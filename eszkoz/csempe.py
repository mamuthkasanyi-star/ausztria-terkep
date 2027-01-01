"""2. lépés: egy z9-es blokk csempéi. Használat: csempe.py blokk_mappa ki_mappa bx_by [x0,y0,x1,y1 csak ezek a z12-csempék]"""
import io, json, os, sys, time, collections
import numpy as np, zstandard, scipy.sparse as sp
from scipy.sparse.linalg import splu
from rasterio.features import rasterize
from rasterio.transform import Affine
sys.path.insert(0, os.path.dirname(__file__)); from kozos import *; from magas import Magas
BE, KI, NEV = sys.argv[1:4]; BX, BY = map(int, NEV.split('_')); os.makedirs(KI, exist_ok=True); T0 = time.time()
X0, Y0 = BX * BL, BY * BL; CSK = [(x, y) for y in range(Y0 // CS, (Y0 + BL) // CS) for x in range(X0 // CS, (X0 + BL) // CS)]
if len(sys.argv) > 4: q = [int(v) for v in sys.argv[4].split(',')]; CSK = [(x, y) for x, y in CSK if q[0] <= x <= q[2] and q[1] <= y <= q[3]]
RAH = 30000; KX0, KY0 = min(x for x, _ in CSK) * CS - RAH, min(y for _, y in CSK) * CS - RAH; KX1, KY1 = (max(x for x, _ in CSK) + 1) * CS + RAH, (max(y for _, y in CSK) + 1) * CS + RAH
alagut = lambda o: o[0] == 'u' and o[2].get('tunnel', 'no') not in ('no', 'building_passage'); tavoli = []
M1 = float(meter((KY0 + KY1) / 2)); S = collections.defaultdict(list)
for l in io.TextIOWrapper(zstandard.ZstdDecompressor().stream_reader(open(f'{BE}/{NEV}.jsonl.zst', 'rb')), encoding='utf-8'):
    o = json.loads(l); a = np.array(o[3], np.int64).reshape(-1, 2)
    o[3] = a
    if a[:, 0].max() < KX0 or a[:, 0].min() > KX1 or a[:, 1].max() < KY0 or a[:, 1].min() > KY1: alagut(o) and tavoli.append(o); continue
    S[o[0]].append(o)
# a területről kinyúló hosszú alagutak távoli szakaszai is kellenek, különben a két blokkban más magasság jönne ki
lanc = {n for o in S['u'] if alagut(o) for n in (o[4][0], o[4][-1])}; uj = True
while uj:
    uj = [o for o in tavoli if o[4][0] in lanc or o[4][-1] in lanc]; tavoli = [o for o in tavoli if o[4][0] not in lanc and o[4][-1] not in lanc]; S['u'] += uj; lanc |= {n for o in uj for n in (o[4][0], o[4][-1])}
lep = lambda s: print('%5.0f s  %s' % (time.time() - T0, s), flush=True); lep({k: len(v) for k, v in S.items()})
mag = Magas(KX0, KY0, KX1, KY1); lep('magasság betöltve')
# ---- utak: osztály, szélesség, sebesség
OSZT = ['motorway', 'trunk', 'primary', 'secondary', 'tertiary', 'unclassified', 'residential', 'living_street', 'service', 'pedestrian', 'track', 'road']
ALAPSEB = [130, 100, 100, 100, 100, 100, 50, 20, 30, 10, 30, 50]; ALAPSZ = [11.5, 9.5, 7.5, 7., 6.5, 5.5, 5.5, 5., 4., 5., 3., 5.]
BURK = {'asphalt': 1, 'concrete': 2, 'paved': 1, 'chipseal': 1, 'sett': 3, 'paving_stones': 4, 'cobblestone': 3, 'gravel': 5, 'fine_gravel': 5, 'compacted': 5, 'unpaved': 5, 'ground': 6, 'dirt': 6, 'grass': 7, 'grass_paver': 7, 'pebblestone': 5, 'wood': 8, 'metal': 9}
def szam(v, alap):
    try: f = float(str(v).split(';')[0].replace(',', '.').replace('m', '').strip())
    except ValueError: return alap
    return f if np.isfinite(f) else alap
def ut_tul(t):
    h = t['highway']; link = h.endswith('_link'); c = OSZT.index(h.replace('_link', '')); korf = t.get('junction') in ('roundabout', 'circular'); egy = -1 if t.get('oneway') == '-1' else 1 if t.get('oneway') == 'yes' or korf or (c == 0 and t.get('oneway') != 'no') else 0
    sav = int(np.clip(szam(t.get('lanes'), 0), 0, 8)); sz = float(np.clip(szam(t.get('width'), 0), 0, 60))
    if not 2 <= sz <= 30: sz = sav * (3.5 if c < 3 else 3.1) + (2.5 if c == 0 else .8) if sav else (5. if link or (egy and c > 1) else ALAPSZ[c])
    ms = t.get('maxspeed', ''); v = {'walk': 7, 'AT:urban': 50, 'AT:rural': 100, 'AT:motorway': 130, 'AT:zone30': 30, 'AT:zone:30': 30, 'none': 130}.get(ms) or szam(ms, 0) or (60 if link else ALAPSEB[c])
    al = t.get('tunnel'); z = (egy == 1) | (egy == -1) << 1 | (t.get('bridge', 'no') != 'no') << 2 | (al not in (None, 'no', 'building_passage', 'avalanche_protector')) << 3 | (t.get('covered', 'no') != 'no' or al in ('avalanche_protector', 'building_passage')) << 4 | korf << 5 | link << 6 | (t.get('lit') == 'yes') << 7 | (t.get('access') in ('private', 'no') and t.get('bus') not in ('yes', 'designated')) << 8 | (t.get('sidewalk') in ('both', 'left', 'yes')) << 9 | (t.get('sidewalk') in ('both', 'right', 'yes')) << 10 | ('maxspeed' in t) << 11
    b = BURK.get(t.get('surface'), 5 if c == 10 and t.get('tracktype') not in ('grade1', None) else 0); return c, sav, int(round(sz * 10)), int(np.clip(v, 0, 255)), z, int(np.clip(szam(t.get('layer'), 0), -20, 20)), b
# 12 m-nél sűrűbb pontsor; az OSM-pont azonosítója a kulcs, a beszúrt pontoké negatív sorszám, a csempehatáron lévőké is
TAV = 12 / M1; pid = {}; PX, PY = [], []
def pont(k, x, y):
    i = pid.get(k)
    if i is None: i = pid[k] = len(PX); PX.append(x); PY.append(y)
    return i
hasz = collections.Counter(); UTL = []
for o in S['u']:
    for n in set(o[4]): hasz[n] += 1
    hasz[o[4][0]] += 1; hasz[o[4][-1]] += 1                # a végpont mindig csomópont
    for n, db in collections.Counter(o[4]).items():
        if db > 1: hasz[n] += 2
uj = -1
for o in S['u']:
    a, nn = o[3], o[4]; L = [pont(nn[0], *a[0])]; csp = [True]; valodi = [True]
    for i in range(1, len(nn)):
        p, q = a[i - 1].astype(float), a[i].astype(float); h = np.hypot(*(q - p)); ts = {(k / np.ceil(h / TAV)): 0 for k in range(1, int(np.ceil(h / TAV)))} if h > TAV else {}
        for t in (0, 1):
            if q[t] != p[t]:
                lo, hi = sorted((p[t], q[t]))
                for g in range(int(lo // CS) + 1, int(np.ceil(hi / CS))): ts[(g * CS - p[t]) / (q[t] - p[t])] = (t, g * CS)
        for f in sorted(ts):
            if not 0 < f < 1: continue
            r = p + (q - p) * f; hat = ts[f] != 0
            if hat: r[ts[f][0]] = ts[f][1]
            L.append(pont(uj, *r)); uj -= 1; csp.append(hat); valodi.append(hat)
        L.append(pont(nn[i], *a[i])); csp.append(hasz[nn[i]] > 1 or i == len(nn) - 1 or a[i][0] % CS == 0 or a[i][1] % CS == 0); valodi.append(True)
    UTL.append((o, L, csp, valodi))
PX, PY = np.array(PX, float), np.array(PY, float); N = len(PX); kulcs = np.zeros(N, np.int64)
for k, i in pid.items(): kulcs[i] = k
lep(f'útpont {N}')
# ---- az úthálózat magassága: a terephez illeszkedő, legkisebb görbületű felület az egész hálózaton egyszerre (csomópontban közös magasság)
benn = (PX >= KX0) & (PX <= KX1) & (PY >= KY0) & (PY <= KY1); D = np.zeros(N); D[benn] = mag(PX[benn], PY[benn]); w = np.zeros(N); kapu = []
# blokkhatárt átlépő alagútlánc: a végei pontosan a terepen vannak, így minden blokkban ugyanaz a magassága
fok_ = collections.Counter(n for o in S['u'] if alagut(o) for n in (o[4][0], o[4][-1])); szomsz = collections.defaultdict(list)
for o in S['u']:
    if alagut(o): szomsz[o[4][0]].append(o); szomsz[o[4][-1]].append(o)
nyilt = {n for o in S['u'] if not alagut(o) for n in o[4]}; volt = set()
for n0 in list(szomsz):
    if n0 in volt: continue
    volt.add(n0); sorb = [n0]; tag = {}
    while sorb:
        for o in szomsz[sorb.pop()]:
            tag[o[1]] = o
            for n in (o[4][0], o[4][-1]):
                if n not in volt: volt.add(n); sorb.append(n)
    a = np.concatenate([o[3] for o in tag.values()]) // BL
    if (a.min(0) != a.max(0)).any(): kapu += [pid[n] for o in tag.values() for n in (o[4][0], o[4][-1]) if fok_[n] == 1 and (o[2]['highway'] != 'service' or n in nyilt)]
for i in kapu:
    if not benn[i]: D[i] = Magas(PX[i], PY[i], PX[i] + 1, PY[i] + 1)(PX[i:i + 1], PY[i:i + 1])[0]
I, J, V, B = [], [], [], []; sor = 0; tI, tJ, tS = [], [], []; fedett = np.zeros(N, bool); szabad = np.zeros(N, bool)
for o, L, _, _ in UTL:
    t = o[2]; hd = t.get('bridge', 'no') != 'no' or t.get('tunnel', 'no') not in ('no', 'building_passage'); L = np.array(L); d = np.maximum(np.hypot(np.diff(PX[L]), np.diff(PY[L])) * M1, .3); u = np.zeros(len(L)); u[:-1] += d / 2; u[1:] += d / 2
    if hd: fedett[L[1:-1]] = True
    else: w[L] += u; szabad[L] = True
    gy = 1e-2 if alagut(o) and t['highway'] == 'service' else 1.           # a menekülő- és üzemi alagút igazodik a főcsőhöz, nem fordítva
    if hd: tI.append(L[:-1]); tJ.append(L[1:]); tS.append(14 * gy * gy / d)
    if len(L) > 2:
        a, b = d[:-1], d[1:]; c = gy * np.sqrt((15. ** 4) * (a + b) / 2) / ((a + b) / 2); k = np.arange(sor, sor + len(a)); sor += len(a); I += [k, k, k]; J += [L[:-2], L[1:-1], L[2:]]; V += [c / a, -c * (1 / a + 1 / b), c / b]
w[fedett | ~benn] = 0; w[kapu] = 1e6; eps = np.where(fedett | ~benn, 1e-9, 1e-4); Q = sp.csr_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), (sor, N)) if V else sp.csr_matrix((1, N)); A = Q.T @ Q
if tI: a, b, c = map(np.concatenate, (tI, tJ, tS)); k = np.arange(len(a)); R = sp.csr_matrix((np.r_[np.sqrt(c), -np.sqrt(c)], (np.r_[k, k], np.r_[a, b])), (len(a), N)); A = A + R.T @ R
H = D.copy(); ww = w.copy()
for it in range(4 if N else 0): H = splu(      # határszéli blokkban lehet, hogy egyetlen út sincs
        (A + sp.diags(ww + eps)).tocsc(), permc_spec='MMD_AT_PLUS_A', options=dict(SymmetricMode=True)).solve((ww + eps) * D); ww = w * np.minimum(1, .5 / np.maximum(np.abs(H - D), 1e-6))
r = np.abs(H - D)[(w > 0) & benn]; r = r if len(r) else np.zeros(1); lep('útmagasság kész; eltérés a tereptől: medián %.2f, 95%%: %.2f, 99%%: %.2f m' % tuple(np.percentile(r, (50, 95, 99))))
# ---- élek csomóponttól csomópontig, csempénként
NEVEK = collections.defaultdict(dict); cst = {c: collections.defaultdict(list) for c in CSK}; jel = dict(el=0, lejt15=0, km=0.)
def nevi(c, s):
    d = NEVEK[c]; return 0 if not s else d.setdefault(s, len(d) + 1)
def ritkit(L, val):
    """Csak azokat a beszúrt pontokat tartja meg, ahol a magasság 5 cm-nél jobban eltér az egyenestől."""
    jo = [0]; i = 0
    while i < len(L) - 1:
        j = i + 1
        while j < len(L) - 1 and not val[j]:
            k = np.arange(i + 1, j + 1); s = np.hypot(PX[L[k]] - PX[L[i]], PY[L[k]] - PY[L[i]]) / max(np.hypot(PX[L[j + 1]] - PX[L[i]], PY[L[j + 1]] - PY[L[i]]), 1e-6)
            if max(abs(PX[L[j + 1]] - PX[L[i]]), abs(PY[L[j + 1]] - PY[L[i]])) > 32000: break        # i2-be férjen a különbség
            if np.abs(H[L[i]] + (H[L[j + 1]] - H[L[i]]) * s - H[L[k]]).max() > .05: break
            j += 1
        jo.append(j); i = j
    return L[jo]
for o, L, csp, val in UTL:
    L = np.array(L); vag = [0] + [i for i in range(1, len(L) - 1) if csp[i]] + [len(L) - 1]; tul = None
    for a, b in zip(vag[:-1], vag[1:]):
        k = L[a:b + 1]; c = (int((PX[k[0]] + PX[k[1]]) / 2 // CS), int((PY[k[0]] + PY[k[1]]) / 2 // CS))
        if c not in cst: continue
        tul = tul or ut_tul(o[2]); q = ritkit(k, val[a:b + 1]); d = np.hypot(np.diff(PX[q]), np.diff(PY[q])) * M1; cst[c]['el'].append((o[1], k[0], k[-1], tul, nevi(c, o[2].get('name')), nevi(c, o[2].get('ref')), q)); jel['el'] += 1; jel['km'] += d.sum() / 1000
        if tul[0] < 10 and d.sum() > 8: jel['lejt15'] += bool((np.abs(H[k[-1]] - H[k[0]]) / (np.hypot(np.diff(PX[k]), np.diff(PY[k])).sum() * M1)) > .15)
lep('élek: %s' % jel)
# ---- házak, vonalak, pontok
FAJTA = {'house': 1, 'detached': 1, 'residential': 2, 'apartments': 2, 'terrace': 2, 'farm': 3, 'farm_auxiliary': 4, 'barn': 4, 'stable': 4, 'cowshed': 4, 'industrial': 5, 'warehouse': 5, 'commercial': 6, 'retail': 6, 'supermarket': 6, 'office': 6, 'church': 7, 'chapel': 7, 'cathedral': 7, 'school': 8, 'hospital': 8, 'public': 8, 'civic': 8, 'kindergarten': 8, 'university': 8, 'hotel': 9, 'garage': 10, 'garages': 10, 'shed': 11, 'hut': 11, 'cabin': 11, 'greenhouse': 12, 'roof': 13, 'carport': 13, 'train_station': 14}
TETO = {'flat': 1, 'gabled': 2, 'hipped': 3, 'half-hipped': 4, 'skillion': 5, 'pyramidal': 6, 'gambrel': 7, 'mansard': 8, 'dome': 9, 'onion': 10, 'round': 11}
VF = {f'{k}={v}': i for i, (k, v) in enumerate([('railway', 'rail'), ('railway', 'light_rail'), ('railway', 'tram'), ('railway', 'narrow_gauge'), ('railway', 'funicular'), ('waterway', 'river'), ('waterway', 'stream'), ('waterway', 'canal'), ('waterway', 'ditch'), ('barrier', 'wall'), ('barrier', 'retaining_wall'), ('barrier', 'guard_rail'), ('barrier', 'fence'), ('barrier', 'hedge'), ('barrier', 'city_wall'), ('power', 'line'), ('power', 'minor_line'), ('aerialway', 'gondola'), ('aerialway', 'cable_car'), ('aerialway', 'chair_lift'), ('aerialway', 'mixed_lift')], 1)}
PF = {k: i for i, k in enumerate(['highway=bus_stop', 'highway=traffic_signals', 'highway=stop', 'highway=give_way', 'highway=crossing', 'highway=street_lamp', 'highway=speed_camera', 'highway=mini_roundabout', 'highway=turning_circle', 'highway=milestone', 'natural=tree', 'natural=peak', 'traffic_sign', 'place=city', 'place=town', 'place=village', 'place=hamlet', 'place=suburb', 'power=tower', 'power=pole', 'barrier=bollard', 'barrier=gate', 'barrier=lift_gate', 'public_transport=stop_position', 'public_transport=platform'], 1)}
SZIN = {'white': 'ffffff', 'grey': '808080', 'gray': '808080', 'red': 'a03020', 'brown': '6b4423', 'black': '202020', 'yellow': 'e8d070', 'beige': 'e0d8c0', 'green': '4a7040', 'blue': '4060a0', 'orange': 'd08040'}
def szin(v):
    v = (v or '').strip().lower(); v = SZIN.get(v, v.lstrip('#')); v = ''.join(c * 2 for c in v) if len(v) == 3 else v
    try: return int(v, 16) | 1 << 24 if len(v) == 6 else 0
    except ValueError: return 0
def suru(a):
    """i2-be férő különbségek: a hosszú szakaszokat felosztja."""
    d = np.abs(np.diff(a, axis=0)).max(1)
    if not len(d) or d.max() < 32000: return a
    k = [a[:1]]; [k.append(np.round(a[i] + (a[i + 1] - a[i]) * (np.arange(1, n + 1) / n)[:, None]).astype(np.int64)) for i in range(len(d)) for n in [int(d[i] // 32000) + 1]]; return np.concatenate(k)
def gyuru(a): return a[:-1] if len(a) > 3 and (a[0] == a[-1]).all() else a
for o in S['h']:
    a = gyuru(o[3]); m = a.mean(0); c = (int(m[0] // CS), int(m[1] // CS))
    if c not in cst or len(a) < 3: continue
    t = o[2]; f = FAJTA.get(t['building'], 0); f = 7 if t.get('amenity') == 'place_of_worship' else 9 if t.get('tourism') in ('hotel', 'guest_house') and f < 3 else 6 if 'shop' in t and f < 3 else f; em = szam(t.get('building:levels'), 0)
    cst[c]['haz'].append((o[1], f, int(np.clip(em, 0, 60) * 2), TETO.get(t.get('roof:shape'), 0), int(min(max(szam(t.get('height'), 0), 0), 400) * 10), szin(t.get('building:colour')), szin(t.get('roof:colour')), [suru(np.r_[a, a[:1]])[:-1]] + [suru(gyuru(np.array(b, np.int64).reshape(-1, 2))) for b in o[4] if len(b) > 7]))
from shapely.geometry import LineString, box
DOB = {c: box(c[0] * CS, c[1] * CS, (c[0] + 1) * CS, (c[1] + 1) * CS) for c in CSK}
for o in S['v']:
    a = o[3]; t = o[2]; lo, hi = a.min(0) // CS, a.max(0) // CS; ls = None
    for cx in range(int(lo[0]), int(hi[0]) + 1):
        for cy in range(int(lo[1]), int(hi[1]) + 1):
            c = (cx, cy)
            if c not in cst: continue
            if (lo == hi).all(): R = [a]
            else: ls = ls or LineString(a); g = ls.intersection(DOB[c]); R = [np.round(np.array(k.coords)).astype(np.int64) for k in getattr(g, 'geoms', [g]) if k.geom_type == 'LineString']
            for q in (r for r in R if len(r) > 1): cst[c]['von'].append((o[1], VF[f"{t['k']}={t['v']}"], int(np.clip(szam(t.get('width'), 0), 0, 200) * 10), (t.get('bridge', 'no') != 'no') | (t.get('tunnel', 'no') != 'no') << 1, suru(q)))
for o in S['p']:
    x, y = o[3][0]; c = (int(x // CS), int(y // CS)); t = o[2]
    if c in cst: n = t.get('name') or (t.get('traffic_sign') or (t['v'] if t['k'] == 'traffic_sign' else '')) or t.get('maxspeed', ''); cst[c]['pont'].append((o[1], PF.get(f"{t['k']}={t['v']}", PF['traffic_sign']), nevi(c, n), x - c[0] * CS, y - c[1] * CS))
lep('házak, vonalak, pontok kész')
# ---- felszín: 1280 x 1280 cella csempénként (kb. 5 m), később rajzolt felülírja a korábbit
FF = {'residential': 2, 'industrial': 3, 'commercial': 3, 'retail': 3, 'railway': 3, 'farmyard': 2, 'construction': 11, 'farmland': 4, 'meadow': 5, 'grassland': 5, 'fell': 6, 'heath': 6, 'grass': 7, 'village_green': 7, 'recreation_ground': 7, 'park': 7, 'garden': 7, 'golf_course': 7, 'playground': 7, 'sports_centre': 7, 'school': 7, 'kindergarten': 7, 'allotments': 7, 'pitch': 7, 'orchard': 8, 'vineyard': 9, 'cemetery': 10, 'quarry': 11, 'scrub': 12, 'forest': 13, 'wood': 13, 'wetland': 16, 'bare_rock': 17, 'rock': 17, 'scree': 18, 'shingle': 18, 'sand': 19, 'glacier': 20, 'parking': 21, 'pedestrian': 21, 'service': 21, 'water': 22, 'reservoir': 22, 'basin': 22, 'riverbank': 22}
SORR = [2, 3, 4, 6, 5, 9, 8, 12, 13, 14, 15, 11, 7, 10, 16, 17, 18, 19, 20, 21, 22]; RG = {f: i for i, f in enumerate(SORR)}; TE = []
for o in S['t']:
    f = FF[o[2]['v']]; f = {'needleleaved': 14, 'broadleaved': 15}.get(o[2].get('leaf_type'), 13) if f == 13 else f; TE.append((RG[f], f, o[3], [np.array(b).reshape(-1, 2) for b in o[4]]))
TE.sort(key=lambda t: t[0]); TB = np.array([[*t[2].min(0), *t[2].max(0)] for t in TE]).reshape(-1, 4)
def felszin(c):
    x0, y0 = c[0] * CS, c[1] * CS; k = np.where((TB[:, 0] < x0 + CS) & (TB[:, 2] > x0) & (TB[:, 1] < y0 + CS) & (TB[:, 3] > y0))[0]
    if not len(k): return np.ones((FELSZIN, FELSZIN), np.uint8)
    e = CS / FELSZIN; return rasterize((({'type': 'Polygon', 'coordinates': [TE[i][2].tolist(), *[b.tolist() for b in TE[i][3]]]}, TE[i][1]) for i in k), (FELSZIN, FELSZIN), fill=1, transform=Affine(e, 0, x0, 0, e, y0), dtype=np.uint8)
def fuz(L, c, ori=True):
    """Pontsorok egy tömbben: kezdőpont (i4, a csempe sarkától) + különbségek (i2)."""
    o = np.array(c) * CS; n = np.array([len(a) for a in L], np.uint32); k = np.array([a[0] - o for a in L], np.int32).reshape(-1, 2); d = [np.diff(a, axis=0) for a in L]; d = np.concatenate(d) if d else np.zeros((0, 2), np.int64)
    if len(d) and np.abs(d).max() > 32767: raise ValueError(f"{c}: túl hosszú szakasz ({np.abs(d).max()} egység)")
    d = d.astype(np.int16); return n, k[:, 0], k[:, 1], d[:, 0], d[:, 1]
ki = {}; lef = {}; rng = np.arange(RACS + 1) * (CS // RACS) if CS % RACS == 0 else np.arange(RACS + 1) * (CS / RACS)
for c in CSK:
    t = {}; C = cst[c]; h, lef[c] = mag.csempe(c); al = float(np.floor(h.min())); t['mag_alap'] = np.array([al], np.float32); t['mag'] = deltaz(np.round((h - al) * 10).astype(np.uint16)); t['felszin'] = felszin(c).ravel()
    E = C['el']; t['ut_id'] = np.array([e[0] for e in E], np.int64)
    for nv, i in (('ut_kezd', 1), ('ut_veg', 2)): t[nv] = np.array([kulcs[e[i]] for e in E], np.int64)
    for nv, j, tp in (('ut_oszt', 0, 'u1'), ('ut_sav', 1, 'u1'), ('ut_szel', 2, 'u2'), ('ut_seb', 3, 'u1'), ('ut_jel', 4, 'u2'), ('ut_szint', 5, 'i1'), ('ut_burk', 6, 'u1')): t[nv] = np.array([e[3][j] for e in E], tp)
    t['ut_nev'] = np.array([e[4] for e in E], np.uint16); t['ut_ref'] = np.array([e[5] for e in E], np.uint16); G = [np.round(np.stack([PX[e[6]], PY[e[6]]], 1)).astype(np.int64) for e in E]
    t['ut_n'], t['ut_x'], t['ut_y'], t['ut_dx'], t['ut_dy'] = fuz(G, c); t['ut_mag'] = np.round((np.concatenate([H[e[6]] for e in E]) if E else np.zeros(0)) * 20).astype(np.int32).clip(-32768, 2 ** 17).astype(np.int32)
    for i, e in enumerate(E):                                 # a csempehatáron lévő végpont kulcsa a helyéből számolt: a szomszéd csempe ugyanazt kapja
        for nv, p in (('ut_kezd', e[1]), ('ut_veg', e[2])):
            if kulcs[p] < 0: t[nv][i] = -(int(round(PX[p])) * (1 << 30) + int(round(PY[p])))
    Z = C['haz']; t['haz_id'] = np.array([z[0] for z in Z], np.int64)
    for nv, i, tp in (('haz_fajta', 1, 'u1'), ('haz_szint2', 2, 'u1'), ('haz_teto', 3, 'u1'), ('haz_mag', 4, 'u2'), ('haz_szin', 5, 'u4'), ('haz_tszin', 6, 'u4')): t[nv] = np.array([z[i] for z in Z], tp)
    t['haz_gy'] = np.array([len(z[7]) for z in Z], np.uint8); t['gy_n'], t['gy_x'], t['gy_y'], t['gy_dx'], t['gy_dy'] = fuz([g for z in Z for g in z[7]], c)
    F = C['von']; t['von_id'] = np.array([f[0] for f in F], np.int64); t['von_fajta'] = np.array([f[1] for f in F], np.uint8); t['von_szel'] = np.array([f[2] for f in F], np.uint16); t['von_jel'] = np.array([f[3] for f in F], np.uint8); t['von_n'], t['von_x'], t['von_y'], t['von_dx'], t['von_dy'] = fuz([f[4] for f in F], c)
    O = C['pont']; t['pont_id'] = np.array([p[0] for p in O], np.int64); t['pont_fajta'] = np.array([p[1] for p in O], np.uint8); t['pont_nev'] = np.array([p[2] for p in O], np.uint16); t['pont_x'] = np.array([p[3] for p in O], np.int32); t['pont_y'] = np.array([p[4] for p in O], np.int32)
    t['nevek'] = '\n'.join(['', *NEVEK[c]]).encode(); ki[c] = becsomagol(t)
csomag_ir(f'{KI}/{NEV}.atcs', ki, dict(blokk=[BX, BY], valtozat=1, lezer=round(float(np.mean(list(lef.values()))), 3), forras='© OpenStreetMap contributors (ODbL); © BEV ALS-Höhenraster (CC BY 4.0); Copernicus DEM GLO-30'))
lep('csomag %.1f MB, %d csempe, út %.0f km, ház %d, 15%%-nál meredekebb él %d, lézeres lefedettség %.0f%%' % (os.path.getsize(f'{KI}/{NEV}.atcs') / 1e6, len(ki), jel['km'], sum(len(cst[c]['haz']) for c in CSK), jel['lejt15'], np.mean(list(lef.values())) * 100))
