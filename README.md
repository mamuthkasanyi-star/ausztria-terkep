# Ausztria-térkép

Nyílt adatokból tömör térképcsempéket készít játékhoz vagy megjelenítőhöz: utak magassággal, házak, felszín, domborzat, megállók, buszjáratok.

![Minta: Bludenz és a Brandnertal](minta-bludenz-brand.jpg)

## Futtatás GitHubon
**Actions → Ausztria-térkép → Run workflow.** Alapértelmezés: Vorarlberg. Egész Ausztriához a *Terület* mezőt üresen kell hagyni.
Az elkészült, ellenőrzött csomagok a **Releases** alá kerülnek. Hibás adatnál nincs közzététel.

## Futtatás helyben
```
python3 -m venv venv && venv/bin/pip install -r requirements.txt
venv/bin/python eszkoz/felbont.py austria-latest.osm.pbf blokk 9.52,46.84,10.24,47.60
venv/bin/python eszkoz/csempe.py blokk ki 269_178
venv/bin/python eszkoz/ellenor.py ki blokk/jaratok.json -
```

Ellenőrző kép (`eszkoz/kep.py`) készítéséhez a `pillow` csomag is kell.

## A csomag felépítése
Egy `.atcs` fájl egy z9-es blokk, benne z12-es csempék. Koordináta: Web Mercator egész egységben (a világ 2^29 egység), a csempe bal felső sarkától. Olvasás: `csomag_olvas` az `eszkoz/kozos.py`-ban.
Nevek: a `nevek` lista 0. eleme üres (nincs név), az `ut_nev`, `ut_ref` és `pont_nev` közvetlenül ebbe mutat. Magasságok: domborzat 0,1 m, utak 0,05 m.

## Források
- © OpenStreetMap contributors, ODbL 1.0
- © BEV, ALS-Höhenraster, CC BY 4.0 (1 m-es lézeres domborzat)
- Copernicus DEM GLO-30: © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018 provided under COPERNICUS by the European Union and ESA; all rights reserved

A kész csomagok az OpenStreetMapből származó adatbázisok, ezért az **ODbL 1.0** vonatkozik rájuk.
