"""1. lépés: az OSM-kivonat szétosztása z9-es blokkokra. Használat: felbont.py be.osm.pbf ki_mappa [lon0,lat0,lon1,lat1]
Blokkonként egy soronkénti JSON (zstd): [fajta, azonosító, címkék, koordináták, ...]; a blokk szélén ráhagyással."""
import io, json, os, sys, time
import numpy as np, osmium, zstandard
sys.path.insert(0, os.path.dirname(__file__)); from kozos import *
BE, KI = sys.argv[1:3]; KERET = [float(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else None; os.makedirs(KI, exist_ok=True); RAH, ALAGUT = 30000, 400000   # kb. 1,5 km; alagútnál kb. 20 km, hogy a hosszú alagút mindkét vége minden érintett blokkban meglegyen
UT = {'motorway', 'trunk', 'primary', 'secondary', 'tertiary', 'unclassified', 'residential', 'living_street', 'service', 'pedestrian', 'track', 'road', *(f'{k}_link' for k in ('motorway', 'trunk', 'primary', 'secondary', 'tertiary'))}
UTC = ('highway', 'name', 'ref', 'lanes', 'width', 'maxspeed', 'oneway', 'bridge', 'tunnel', 'covered', 'junction', 'layer', 'surface', 'tracktype', 'service', 'access', 'bus', 'lit', 'sidewalk', 'incline')
HZC = ('building', 'building:levels', 'height', 'roof:shape', 'roof:levels', 'roof:height', 'roof:colour', 'roof:material', 'building:colour', 'building:material', 'amenity', 'shop', 'tourism', 'man_made')
VON = {'railway': {'rail', 'light_rail', 'tram', 'narrow_gauge', 'funicular'}, 'waterway': {'river', 'stream', 'canal', 'ditch'}, 'barrier': {'wall', 'retaining_wall', 'guard_rail', 'fence', 'hedge', 'city_wall'}, 'power': {'line', 'minor_line'}, 'aerialway': {'gondola', 'cable_car', 'chair_lift', 'mixed_lift'}}
PON = {'highway': {'bus_stop', 'traffic_signals', 'stop', 'give_way', 'crossing', 'street_lamp', 'speed_camera', 'mini_roundabout', 'turning_circle', 'milestone'}, 'natural': {'tree', 'peak'}, 'traffic_sign': None, 'place': {'city', 'town', 'village', 'hamlet', 'suburb'}, 'power': {'tower', 'pole'}, 'barrier': {'bollard', 'gate', 'lift_gate'}, 'public_transport': {'stop_position', 'platform'}}
PNC = ('name', 'ref', 'direction', 'maxspeed', 'population', 'ele', 'shelter', 'crossing', 'traffic_sign', 'height', 'leaf_type', 'bus')
TER = {'landuse': {'forest', 'meadow', 'grass', 'farmland', 'orchard', 'vineyard', 'residential', 'industrial', 'commercial', 'retail', 'farmyard', 'cemetery', 'quarry', 'construction', 'railway', 'allotments', 'recreation_ground', 'village_green', 'reservoir', 'basin'},
       'natural': {'wood', 'water', 'scrub', 'grassland', 'heath', 'bare_rock', 'scree', 'glacier', 'wetland', 'sand', 'shingle', 'fell', 'rock'}, 'leisure': {'park', 'pitch', 'garden', 'golf_course', 'playground', 'sports_centre'}, 'amenity': {'parking', 'school', 'kindergarten'}, 'waterway': {'riverbank'}, 'highway': {'pedestrian', 'service'}}
ki = {}
def sor(x0, y0, x1, y1, o, RAH=RAH):
    s = None
    for bx in range(int(x0 - RAH) // BL, int(x1 + RAH) // BL + 1):
        for by in range(int(y0 - RAH) // BL, int(y1 + RAH) // BL + 1):
            if (bx, by) not in ki: ki[bx, by] = zstandard.ZstdCompressor(level=3).stream_writer(open(f'{KI}/{bx}_{by}.jsonl.zst', 'wb'))
            s = s or (json.dumps(o, ensure_ascii=False, separators=(',', ':')) + '\n').encode(); ki[bx, by].write(s)
def pontok(l):
    a = np.array([(n.lon, n.lat) for n in l if n.location.valid()]);
    if len(a) < 1: return None
    return np.round(np.stack(egyseg(a[:, 0], a[:, 1]), 1)).astype(np.int64)
def bent(a):
    if KERET is None: return True
    return a[:, 0].max() >= K0[0] and a[:, 0].min() <= K1[0] and a[:, 1].max() >= K0[1] and a[:, 1].min() <= K1[1]
if KERET: K0 = egyseg(KERET[0], KERET[3]); K1 = egyseg(KERET[2], KERET[1]); K0 = [v - RAH for v in K0]; K1 = [v + RAH for v in K1]
cimke = lambda t, L: {k: t[k] for k in L if k in t}
szam = dict(ut=0, haz=0, terulet=0, vonal=0, pont=0, jarat=0); t0 = time.time(); jar = []
kulcs = osmium.filter.KeyFilter('highway', 'building', 'landuse', 'natural', 'leisure', 'amenity', 'railway', 'waterway', 'barrier', 'power', 'aerialway', 'place', 'traffic_sign', 'public_transport', 'route')
terulet = osmium.filter.KeyFilter('building', 'landuse', 'natural', 'leisure', 'amenity', 'waterway', 'highway')
index = os.environ.get('OSM_INDEX', 'flex_mem')
for o in osmium.FileProcessor(BE).with_locations(index).with_areas(terulet).with_filter(kulcs):
    t = o.tags
    if o.is_node():
        for k, L in PON.items():
            v = t.get(k)
            if v and (L is None or v in L) and o.location.valid():
                x, y = (int(round(float(q))) for q in egyseg(o.lon, o.lat)); a = np.array([[x, y]])
                if bent(a): sor(x, y, x, y, ['p', o.id, dict(cimke(t, PNC), k=k, v=v), [x, y]]); szam['pont'] += 1
                break
    elif o.is_way():
        h = t.get('highway')
        if h in UT and t.get('area') != 'yes':
            if h == 'service' and t.get('service') in ('parking_aisle', 'drive-through'): continue
            p = [n for n in o.nodes if n.location.valid()]
            if len(p) < 2: continue
            a = pontok(p)
            if bent(a): sor(*a.min(0), *a.max(0), ['u', o.id, cimke(t, UTC), a.ravel().tolist(), [n.ref for n in p]], ALAGUT if t.get('tunnel', 'no') not in ('no', 'building_passage') else RAH); szam['ut'] += 1
            continue
        for k, L in VON.items():
            if t.get(k) in L:
                a = pontok(o.nodes)
                if a is not None and len(a) > 1 and bent(a): sor(*a.min(0), *a.max(0), ['v', o.id, dict(cimke(t, ('name', 'width', 'height', 'bridge', 'tunnel', 'voltage', 'gauge', 'electrified')), k=k, v=t[k]), a.ravel().tolist()]); szam['vonal'] += 1
                break
    elif o.is_area():
        haz = t.get('building') not in (None, 'no'); fajta = None
        if not haz:
            for k, L in TER.items():
                if t.get(k) in L: fajta = (k, t[k]); break
            if fajta is None or (fajta[0] == 'highway' and t.get('area') != 'yes') or t.get('location') == 'underground': continue
        for ko in o.outer_rings():
            a = pontok(ko)
            if a is None or len(a) < 4 or not bent(a): continue
            b = [pontok(r).ravel().tolist() for r in o.inner_rings(ko)]; azon = o.orig_id() * (1 if o.from_way() else -1)
            if haz: sor(*a.min(0), *a.max(0), ['h', azon, cimke(t, HZC), a.ravel().tolist(), b]); szam['haz'] += 1
            else: sor(*a.min(0), *a.max(0), ['t', azon, dict(k=fajta[0], v=fajta[1], **cimke(t, ('leaf_type', 'surface', 'name'))), a.ravel().tolist(), b]); szam['terulet'] += 1
    elif o.is_relation() and t.get('route') in ('bus', 'trolleybus') and t.get('type') == 'route':
        jar.append(dict(id=o.id, szam=t.get('ref', ''), nev=t.get('name', ''), honnan=t.get('from', ''), hova=t.get('to', ''), utak=[m.ref for m in o.members if m.type == 'w' and not m.role.startswith('platform')], megallok=[[m.type, m.ref, m.role] for m in o.members if m.role.startswith(('stop', 'platform'))])); szam['jarat'] += 1
for f in ki.values(): f.close()
if KERET: L = [b for b in ki if b[0] * BL < K1[0] and (b[0] + 1) * BL > K0[0] and b[1] * BL < K1[1] and (b[1] + 1) * BL > K0[1]]
else: L = list(ki)
json.dump(sorted(L), open(f'{KI}/blokkok.json', 'w')); json.dump(jar, open(f'{KI}/jaratok.json', 'w'), ensure_ascii=False, separators=(',', ':'))
print(szam, 'blokk', len(L), 'idő', round(time.time() - t0), 's')
