# sculta-fem: Hauptbericht seit Commit 902f4ba

Stand: Branch `feat/sculta-fem`. 154 Tests grün (`cargo test -p sculta-fem --release`), clippy sauber
(`-D warnings`, alle Ziele), `wasm32`-Check der Bibliothek grün,
`cargo doc` ohne Warnungen. Das Tool ist ein linear-elastischer Vorab-Check und ersetzt keine Berechnung nach Norm.
Zahlen und Herleitungen: `VALIDATION.md` (Tabellen), `contribute/sculta-fem.md` (Design), `README.md` (Bedienung).
`OVERNIGHT_REPORT.md` ist der Bericht der ersten Nacht (historisch, Stand Commit 57c47d1).

## 1. Was neu ist

| Neu | Wofür | Aufruf |
|---|---|---|
| tet10 (quadratische Tetraeder) | gekrümmte Teile, Bohrungen, Kerben | `--elem tet10` |
| Voxel-Füllgradzellen („Cut Cells") + Wandextrapolation | Voxel-Pfad ohne Treppenfehler an Rändern | Standard, `SCULTA_FC=off` schaltet ab |
| Druck auf der CAD-Oberfläche | Lasten stimmen exakt (Kraft und Moment) | automatisch |
| Mehrgitter-Löser | große Modelle | `--precond mg` (Standard) |
| Frame: Balken, Timoshenko, Knicken, **Kippen** | Rohrrahmen, Wellen, I-/U-Träger | `sculta-fem frame spec.json` |
| Shell (MITC4) + **Netzgeneratoren** | Bleche, Platten, Kasten-/U-/Hutprofile | `sculta-fem shell spec.json` |
| Normprofile | Name statt Maße: IPE, HEA/HEB, RHS, SHS, CHS, L (Winkel) | `"section": "IPE200"` / `"L100x50x8"` |
| Nachweise | Sicherheit, Durchbiegung, Verdikt-Kopfzeile | `--required-sf`, `max_deflection` |
| Konvergenzcheck | „Ist das Netz fein genug?" | `--converge` |
| Selektoren `near()`, `box()`, `line()` | lokale Lasten/Lager | in jedem Selektor |
| Wärmedehnung | ΔT-Lasten (Voxel, tet10, Frame, Schale) | `--delta-t`, `--alpha` |
| VTK-Export | ParaView | `--vtk out.vtk` |
| MCP: vier Tools | `fem_check`, `fem_materials`, `fem_frame`, `fem_shell` (~1 400 Token in `tools/list`) | `sculta-fem mcp` |

## 2. Wie bedienen (alle Beispiele wurden ausgeführt)

```bash
# Voxel (Standard): Kragarm 200x20x10 mm, 100 N -> SF 4,23, u_max 0,758 mm, Spitze 57 MPa
printf 'units("mm")\nbeam = box(200, 20, 10)\n' | sculta-fem run - --fix min_x --load max_x --force 0,0,-100 --voxel 2.5
# derselbe Balken mit Tetraedern und Konvergenzcheck (Verdikt "check", Spitze -6 %)
printf 'units("mm")\nbeam = box(200, 20, 10)\n' | sculta-fem run - --elem tet10 --fix min_x --load max_x --force 0,0,-100 --converge
# beidseitig eingespannter Stab, 50 K Erwärmung: Zwangsspannung 126 MPa
printf 'units("mm")\nbar = box(100, 10, 10)\n' | sculta-fem run - --fix-axes 'min_x|max_x:x' --delta-t 50
# lokales Auflager: nur ein Fleck der Fläche (Teil ist um 0 zentriert)
printf 'units("mm")\nbar = box(100, 40, 10)\n' | sculta-fem run - --fix 'near(-50,0,0,25)' --load max_x --force 0,0,-50
# Welle mit Torsion + Zahnradkraft (Handrechnung im Skript), Heatmap per --heatmap out.png
sculta-fem run crates/sculta-fem/examples/shaft.sculta --mat c45 --voxel 1.0 --fix-axes 'r>11&z>7&z<10:r' --fix-axes 'r>11&z>150&z<153:r' --fix-axes 'r<3&z<1:z' --torque 'r<11&z>185:0,0,100' --torque 'r>14&z>59&z<81:0,0,-100' --load 'r>14&z>59&z<81&x>1' --force -2000,0,0
```

```bash
# Rohr-Kragarm (JSON-Datei): Verdikt FAILED: DEFLECTION (1,70 mm > L/300)
sculta-fem frame crates/sculta-fem/examples/frame_cantilever.json
# I-Träger 3 m mit Einzellast am Obergurt: Kippfaktor 3,0 (BUCKLING_LTB, wenn er unter required_sf fällt)
sculta-fem frame crates/sculta-fem/examples/frame_ibeam_ltb.json
# Platte, eine Kante eingespannt, Flächendruck (Netz wird erzeugt): SF 1,70
sculta-fem shell crates/sculta-fem/examples/shell_plate.json
# Kastenprofil 20x20x1 mm als Kragarm, 100 N an der Spitze: SF 3,0
sculta-fem shell crates/sculta-fem/examples/shell_box_beam.json
```

Shell-Netzgeneratoren (`mesh`): `plate` (a, b, n, m, t, pressure), `cylinder` (r, l, n, m, t, `angle`), `profile` (`box`, `L`, `U`, `hat`;
b, h, c, l, m, n/nb/nh, t). Lager/Lasten auf Kantenmengen (`x0 x1 y0 y1`, `z0 z1 a0 a1`, `face`, auch `edge:x0`) oder `near:[x,y,z]`;
eine Mengenlast ist die Gesamtkraft, nach Kantenlänge verteilt. Explizites Netz (`nodes`+`quads`) bleibt möglich, beides zugleich ist ein Fehler.
`material` gilt in allen Tools, `mat` ist überall Alias. Frame-Schnitte: `tube rod rect rect_tube i u`. Lastangriffshöhe: `"z_a": "top"|"bottom"|Abstand`.
Selektoren prüfen **ganze Flächen**: lange Flächen müssen im Profil geteilt werden.

## 3. Genauigkeit (gemessen, Details in VALIDATION.md)

| Fall | voxel | tet10 |
|---|---|---|
| Kragarm Spitze (Balkentheorie) | -0,59 % | -0,48 % |
| Kragarm Randfaser-Spannung | -1,25 % | 0,00 % |
| Wellentorsion | -0,04 % (vorher +2,2 %) | +0,06 % |
| Kirsch `Kt_net`, h=0,8 / 0,625 (h=1,0: -3,4 %, h=1,25: -6,6 %) | +0,1 % / +0,6 % | -0,1 % |
| Lamé-Rohr Umfangsspannung | -0,01 % / +0,22 % (vorher +6,2 / +8,3 %) | innerhalb 0,3 % |
| NAFEMS LE1, h=0,05 / 0,025 / 0,0125 | -3,1 / -0,6 / -2,3 % (vorher -16,7 / -12,4 / -8,5 %) | -1,3 % |
| NAFEMS LE10 Kante D | +2,7 % (h=0,05), -0,8 % (h=0,025); h=0,1: -19,7 % | +11 … +22 % |
| Kragarm Maße quer zum Gitter, h=3 / 1,5 | -14 % / -4,0 % (vorher -45 % / -17 %) | |

Shell (MITC4): Navier-Platten +0,07 / -0,09 %, Scordelis-Lo -0,2 %, Rohr mit Einzelkräften -2,6 %, Halbkugel +1,0 %, verdrillter Balken
24x4 +0,8 %, Kastenträger -0,1 % (generiert 20x16: -0,23 %), mit Dreiecken -7,7 % (zu steif).
Frame: Kragarm/Balken/L-Rahmen/Torsion 1e-6, Rohrbogen 0,003 %. Euler 1-4 und Portal ≤ 0,02 %.
**Kippen:** konstantes Moment mit Wölbung +0,001 %, Einzellast Feldmitte (C1 = 1,365) -0,2 %, Obergurtlast -1,05 %, Untergurt -0,03 %,
Rechteck ohne Wölbung +0,29 %, Kragträger 4,013 +0,05 %, U-Profil Torsionsbiegeknicken (EN 1993-1-1 6.3.1.4) 6 Stellen identisch.
Wärme: freier Würfel exakt, eingespannter Stab -126 MPa exakt, Gradienten-Kragarm 0,480 mm, Zylinder T = k·r voxel -1,5 %.
Modal: Kragarm f1 209,4 gegen 208,9 Hz; Welle f1 3035 gegen 3064 Hz (Balken, -0,9 %). Starrkörpermoden (freie Rotation) werden erkannt und zuerst als `rigid` gelistet; `--modes 2 --voxel 2` an der Welle konvergiert in 189 Iterationen (~11 s; vorher 500 Iterationen ohne Konvergenz). Löser: Mehrgitter 29 statt 561 Iterationen bei Steifigkeitssprung 1:124.

## 3b. Normprofil-Bibliothek (`src/profiles.rs`, `tests/profiles.rs`)

Profilname statt Maße; die Kennwerte werden aus den Nennmaßen gerechnet (Ausrundungen, Eckradien), nicht aus Tabellen übernommen.
Familien: IPE 80-400, HEA/HEB 100-400, `RHS<h>x<b>x<t>`, `SHS<a>x<t>`, `CHS<d>x<t>`, Winkel `L<a>x<t>` / `L<a>x<b>x<t>`.
Belegt gegen veröffentlichte Werte (Quellen im Kopf von `tests/profiles.rs`, gelesen 2026-12-15, Werte vom Herausgeber auf 3 Stellen gerundet):
ArcelorMittal Orange Book (IPE node/6, HE node/16, Winkel node/220 und node/225), eurocodeapplied.com (RHS-/CHS-Tabellen nach EN 10210-2).

| Größe | Toleranz im Test | gemessen |
|---|---|---|
| A, Iy, Iz (I/H, RHS, CHS) | 1 % | ≤ 0,95 % (IPE200 Iz) |
| Iw (I/H) | 3 % | ≤ 0,1 % |
| It, I/H | 5 % | IPE ≤ 0,6 %, **HE −3,1 … +2,2 %** (HEB zu weich = konservativ, HEA +2 % unkonservativ) |
| It, RHS/CHS | 5 % | ≤ 0,3 % |
| Winkel L: A, Iy, Iz, Iu, Iv | 1 % | ≤ 0,6 % (6 Größen) |
| Winkel L: It (dünnwandig) | 15 % | −9 … −12 % (konservativ) |

Offen: Die genaue It-Formel für gewalzte HE-Profile (SCI P385) war nicht zugänglich; ±1,5 % wären nur mit ihr ohne Kurvenanpassung erreichbar.
Winkel: lokale Achsen = Hauptachsen (y = u, z = v), Biegeknicken um v gegen Euler 0,05 %; Kippen/Biegedrillknicken **nicht** abgedeckt, jedes Ergebnis warnt.
Tabellenradien der Winkel sind genähert (r1 = 1,25 t, r2 = r1/2). Zwei gewünschte Größen (L100x50x8, L100x75x8) stehen nicht im Orange Book.
Reproduzierbar: `cargo test -p sculta-fem --release --test profiles -- --nocapture`.

## 4. Grenzen

* Nur linear-elastisch, kleine Verformungen, kein Kontakt, keine Plastizität, keine Ermüdung; Dynamik nur Eigenfrequenzen.
* Spitzen an Einspannungen, Lasteinleitungen, scharfen Innenkanten sind Singularitäten (wachsen mit dem Netz): der Nachweis nutzt die Spannung
  **außerhalb** dieser Zone, `--converge` meldet `singular?`.
* Voxel-Spitzenwert (`vm_surf_max`) ist der nachbarbestätigte Wert (zweitgrößter in 1,5 Zellen); Einzelzellmaximum als `peak_raw`
  (`SCULTA_PEAK=raw` stellt es zum Kopfwert). Grobe Netze (Bohrung < 10 Zellen im Durchmesser): Kirsch noch 3-7 % niedrig; für Kerben `--converge` oder tet10.
* tet10: ~10x langsamer, nur Einzelteil/statisch, > 200 000 Knoten abgelehnt, Wände < ~1,2 Zellen verlieren Volumen. LE10-Ecke D schwankt (Größenordnung lesen).
* Shell: grobe/verzerrte Netze einige Prozent zu weich, Dreiecke zu steif; Drehung um die Flächennormale stabilisiert; Linien-Lager sind etwa eine Zelle breit.
* Kippen: Lasten greifen im Schubmittelpunkt an, außer `z_a` (nur Punktlasten); U-Profil ohne Wagner-Term der schwachen Achse (Mz) → unkonservativ,
  wird gewarnt; Verwölbung läuft durch Knoten kontinuierlich; keine Bimomentenspannung; Vorverformung vernachlässigt; Biegedrillknicken/Kippen von L-Profilen nicht abgedeckt (Warnung).
  Die Warnung „L/h < 10“ bezieht sich auf kollineare Segmentketten (ein in der Mitte geteilter Träger zählt als ein Träger); die Knick-Schlankheit (Euler/Johnson, `k_eff`) rechnet noch je Polygon-Abschnitt.
* Wärme: α und E temperaturunabhängig, keine Wärmeleitung. **NAFEMS LE11 fehlt** (Geometrie nur als Bild); Ersatz: analytischer Zylinder. LE3, LE5, Raasch-Haken nicht gebaut.
* Die alte Aussage „Voxel unterschätzt Kerben um 5-7 %" gilt nur noch für grobe Netze (siehe oben).

## 5. Reparaturen und Agent-Test

Lastfehler (Druck/Kraft verlor bis ~15 % an falsch zugeordneten Randflächen) behoben, Kraft und Moment der CAD-Flächen stimmen
(`tests/loadbalance.rs`); Shell-Drillsteifigkeit `G·t·A·t²/(t²+100A)` statt ~7 % zu weicher Konstante; LE10-Lagerung nur auf der Kantenmitte.
Ein frischer Agent, der nur `tools/list` las, wurde mit Winkelhalter, Welle, Rohrrahmen, Blechkonsole, Wärme, Konvergenz und absichtlichen
Fehleingaben getestet. Folge: Kopfzeile `FEM|FRAME|SHELL <Verdikt> | SF | Spitze | u_max`, `part:"NAME"`-Hinweis, Bauteil-Ausdehnung bei
leerem Selektor, Fehler bei unbekannten Argumenten (statt stillem Ignorieren, z. B. `material` ohne Alias), Einheiten-Warnung ohne `units("mm")`,
„NOT CHECKED" bei Last auf eingespanntem Knoten, `peak_raw` nur bei > 3 % Abweichung. Aufrufe bis zum richtigen Ergebnis meist 1-2.

## 6. Offene Punkte

* **Adaptive tet10-Verfeinerung (`--adapt N` / MCP `adapt`, 0-8 Zyklen):** fertig, aber mit bekannter Grenze. Konforme Longest-Edge-Bisektion
  (`tetrefine.rs`), ZZ-Indikator (Elementspannung gegen knotengemittelte), Markierung bei Spannungssprung > 10 % von p99 und Kante > h/4, Stopp bei
  < 2 % Spitzenänderung; ein Zyklus wird verworfen, wenn der Mindest-Diederwinkel unter 8° (bzw. die Hälfte des Ausgangswerts) fiele.
  Kirsch ab h = 2,5: +1,0 % bei 156 k DOF statt 450 k (gleichmäßig h = 1,25). **LE1 erreicht die 2 % nicht** (ab h = 0,1: -14,8 -> -7,3 %): die Platte hat
  1-2 Gitterzellen über der Dicke, die Bisektion halbiert dort die Diederwinkel, die Qualitätssperre bricht ab; gleichmäßig h = 0,06 (-2,1 %) bleibt der
  bessere Weg. LE10 bleibt bei ca. -30 % (Lagerungsmodell, nicht Netz). Abhilfe wäre ein echtes Octree-/BCC-Gitter mit Isosurface Stuffing
  (Labelle-Shewchuk) statt Bisektion des fertigen Netzes. Zusätzlich repariert `upgrade_tet10` jetzt Elemente mit negativer Jacobi-Determinante.
* **Nicht committen:** das Build-Verzeichnis `crates/sculta-fem/target/` (93 MB; `.gitignore` deckt nur `/target`), `desk_scene.png` im Repo-Wurzelverzeichnis.
  Die untracked Quelldateien gehören dagegen dazu (siehe `git status`).
* Mehrere Lastfälle für Frame/Shell, Wagner-Term für U-Profil bei Mz, Lasthöhe für Linienlasten, L-Profil-Kippen, Kontakt, Ermüdung.
* Integration in den Haupt-`sculta-mcp` hinter einem Feature (heute eigener Server).

## 7. Tests laufen lassen

```bash
cargo test -p sculta-fem --release
cargo test -p sculta-fem --release --test nafems -- --nocapture --test-threads=1
```

Umgebungsschalter: `SCULTA_FC=off` (alte Zellbelegung), `SCULTA_PEAK=raw` (Einzelzell-Spitze), `SCULTA_FEM_THREADS=N`, `SCULTA_TET_PRECOND=jacobi`,
`SCULTA_MCP_ROOT=DIR[:DIR]`. Die frühere `SCULTA_ADAPT_*`-Entwicklungsschalter gibt es nicht mehr (feste Konstanten in `tetfem.rs`).
