# sculta-fem – Nachtbericht

**Stand:** Branch `feat/sculta-fem`, **nichts committet** (alles liegt als ungetrackte/geänderte Dateien im Arbeitsverzeichnis: `crates/sculta-fem/`, `contribute/sculta-fem.md`, kleine Änderungen in `Cargo.toml`, `Cargo.lock`, `contribute/README.md`). `clippy` und das Target `wasm32` waren nicht installiert, diese Prüfungen wurden **nicht** ausgeführt (der Code ist nur „per Auge" clippy-sauber). Keine Warnungen im `rustc`-Build.

**Letzter Testlauf:** `cargo test -p sculta-fem --release`: **44 bestanden, 0 fehlgeschlagen**. Debug-Lauf: 34 bestanden, 0 fehlgeschlagen, 10 bewusst übersprungen (große Modelle, nur im Release-Build sinnvoll). `cargo build` für den ganzen Workspace: grün.

## Was sculta-fem jetzt kann

Ein optionales Zusatz-Crate in reinem Rust (keine neuen Abhängigkeiten, nicht im Default-Build von Sculta). Ein KI-Agent modelliert ein Teil in Sculta und fragt direkt danach: „Hält das?"

- **Statische Festigkeit:** Das Teil wird in Würfelzellen (Voxel) zerlegt und linear-elastisch gerechnet (Hexaeder-Elemente, matrixfreier CG-Löser mit Mehrgitter-Vorkonditionierer, mehrere Threads). Ergebnis: Verschiebung, von-Mises-Spannung (Median, p99, Maximum, auch an der Oberfläche) und **Sicherheitsfaktor SF = Streckgrenze / p99**. Exit-Code 3, wenn SF < 1.
- **Lasten und Lager:** Kraft (Summe in N), Druck, Drehmoment, Eigengewicht; Einspannung ganzer Flächen oder nur einzelner Achsen, dazu **radiale Lagersitze** (Welle darf sich drehen und gleiten). Flächen werden per Selektor gewählt (`min_x`, `top`, `x<V`, `r<V`, `a&b`, `a|b`, `!a`).
- **Oberflächen- und Kerbspannungen:** Die Spannung wird zur Oberfläche hin extrapoliert (dort versagen Bauteile) und an freien Flächen korrigiert. Kerben und Löcher werden dadurch auf etwa 5–7 % genau (siehe Regeln unten).
- **Eigenfrequenzen und kritische Drehzahl (neu):** `--modes N` liefert die untersten N Eigenfrequenzen in Hz, effektive Masse je Richtung, Art der Schwingung (Biegung, Axial, Torsion) und `n = 60·f1` als kritische Drehzahl. Ohne Lasten und Lager rechnet es frei-frei und listet Starrkörperbewegungen auf. Bild der Schwingform mit `--mode-png K out.png`.
- **Baugruppen mit mehreren Werkstoffen (neu):** `--part bracket:pla --part pin:steel` rechnet mehrere Teile verklebt (verbundene Knoten) mit eigenen Werkstoffen auf einem gemeinsamen Gitter. Ausgabe je Teil (p99, Maximum, SF) und das schwächste Teil bestimmt das Ergebnis. Selektoren lassen sich auf ein Teil einschränken: `part:pin:z>12.9`.
- **Lastfälle:** mehrere Lastfälle (`--case`) auf demselben Modell, Gitter und Löser werden wiederverwendet; Ausgabe je Fall plus schlechtester SF.
- **Bilder:** Heatmap der Spannung (`--heatmap`), verformte Form (`--deformed`, auf ca. 5 % der Diagonale skaliert), Schwingform (`--mode-png`); Ansichten iso, quad, front, top …
- **Für Agenten:** Kommandozeile `sculta-fem run …` und ein MCP-Server (`sculta-fem mcp`) mit nur zwei Tools (`fem_check`, `fem_materials`, zusammen ca. 650 Token). Fehler sind kurze, klare Meldungen (Selektor trifft nichts, Teil schwebt, Last verschwindet …). Werkstoffe: Stahl-Sorten, Edelstahl, Aluminium, Titan, PLA, PETG, ABS, PA12 oder frei (`custom`).

## Validierung (alle Phasen, Release-Build)

Stahl E = 210 GPa, ν = 0,3; Referenz jeweils analytisch bzw. Handrechnung.

| Fall | Referenz | gemessen | Abweichung |
|---|---|---|---|
| Zugstab 100×10×10, F = 1000 N: Verschiebung | 0,004762 mm | 0,004744 mm | −0,4 % |
| Kragarm 200×20×10, F = 100 N: Durchbiegung (4 Zellen Dicke) | 0,7619 mm | 0,7574 mm | −0,6 % |
| Kragarm: Randfaserspannung (Oberfläche) | 30,00 MPa | 29,63 MPa | −1,3 % |
| Kragarm grob (2 Zellen Dicke): kein Schublocking | 0,7619 mm | 0,7563 mm | −0,7 % |
| Welle, Torsion 10 N·m: Verdrehwinkel | 7,882e-4 rad | 8,054e-4 rad | +2,2 % |
| Dickwandiges Rohr, Innendruck (Lamé): Aufweitung außen | 6,349e-4 mm | 6,686e-4 mm | +5,3 % (h = 1) |
| Dickwandiges Rohr: Ringspannung r = 15 | 9,259 MPa | 9,837 MPa | +6,2 % (bis +8,3 % bei grobem Gitter) |
| Kragarm Eigengewicht: Durchbiegung | 0,008801 mm | 0,008734 mm | −0,8 % |
| Platte mit Loch (Kirsch), Oberflächen-Vergleichsspannung | 30,2 MPa | 28,1 / 28,7 MPa (h = 1,25 / 1,0) | −6,9 % / −5,0 % |
| Gestufte Welle, Torsionsschub Ø20 / Ø32 | 63,66 / 15,54 MPa | 61,06 / 14,49 MPa | −4,1 % / −6,8 % |
| Gestufte Welle, Durchbiegung unter dem Zahnrad | 0,01094 mm | 0,01059 mm | −3,2 % |
| Gestufte Welle, Vergleichsspannung Ø32 (Mittel) | 28,61 MPa | 26,01 MPa | −9,1 % |
| Schulter mit Radius 3: Kerbfaktor | Kt ≈ 1,3–1,5 | 1,48 | im Bereich |
| **Modal:** Kragarm f1 (Biegung, dünne Achse) | 208,9 Hz | 209,4 Hz | +0,2 % |
| Kragarm f2 (andere Achse) | 417,8 Hz | 415,8 Hz | −0,5 % |
| Kragarm 2. Biegung | 1309,0 Hz | 1297,3 Hz | −0,9 % |
| Kragarm 1. Torsion | 2970,5 Hz | 2995,9 Hz | +0,9 % |
| Frei-frei-Balken, 1. Biegung (6 Starrkörpermoden erkannt) | 1329,0 Hz | 1317,0 Hz | −0,9 % |
| Gestufte Welle f1 (Lagerabstand 143 mm) gegen 1-D-Balkenmodell | 3063,9 Hz | 3082,8 Hz | +0,6 % |
| **Baugruppe:** Stab Stahl 50 + Alu 50 in Reihe, Spitzenverschiebung | 9,627e-3 mm | 9,589e-3 mm | −0,4 % |
| Parallele Stäbe (Stahl\|Alu\|Stahl): Kraftanteil Stahl | 0,8589 | 0,8588 | −0,01 % |
| Modal einer in zwei gleiche Hälften geteilten Baugruppe | identisch | identisch | < 1e-4 |

Für die Beispielwelle ergibt sich f1 ≈ 3083 Hz, also eine kritische Drehzahl von rund **185 000 U/min** (kurze, dicke Welle; Gyroskopie, Lagersteifigkeit und aufgesetzte Massen sind nicht im Modell, die Zahl ist nur eine grobe Obergrenze).

## Geschwindigkeit (8 Threads, Mehrgitter-CG, Toleranz 1e-7)

| Fall | Zellen | Iterationen | Zeit |
|---|---|---|---|
| Kragarm h = 1,25 | 20 480 | 21 | 0,12 s |
| Zahnrad z20 | 18 336 | 50 | 0,55 s |
| Gewindebolzen | 61 815 | 33 | 0,46 s |
| Kirsch-Platte h = 1 | 99 600 | 29 | 0,77 s |
| Gestufte Welle h = 1 | 125 260 | 103 | 2,2 s |
| Rohr h = 0,8 | 221 400 | 18 | 1,1 s |
| Stahlkern in PA12 (Steifigkeitssprung 1:124), Baugruppe | 64 000 | 29 (Jacobi: 561) | 0,5 s |
| Modal: Kragarm, 6 Moden | 40 000 | 20 | 2,2 s |
| Modal: gestufte Welle, 4 Moden | 125 260 | 101 | ca. 24 s (Rechner war stark ausgelastet) |

Das Mehrgitter ist 3,5–7× schneller als einfaches Jacobi-CG; schon mit einem Thread schneller als Jacobi mit acht.

## Grenzen und Faustregeln

- **Treppenstufen der Voxel:** Gekrümmte Flächen werden Stufen. Gerechnet wird mit p99 statt Maximum; an gekrümmten Wänden mit 8–10 Zellen Wandstärke sind **etwa ±9 %** bei Verschiebungen realistisch, und die Abweichung ist nicht monoton in h.
- **Kerbregel:** mindestens 4–5 Zellen über den Loch- oder Kerbradius. Ist ein Ausrundungsradius kleiner als 3 Zellen, ist die Spitze nicht aufgelöst: Kt-Reserve etwa 1,2 einplanen oder `--voxel` verfeinern. Die Vergleichsspannung an Kerben ist leicht zu niedrig (5–7 %).
- **Singularitäten:** Einspannkanten und Lasteinleitungskanten liefern unbegrenzte Spitzen. Nach p99 beurteilen, nicht nach Maximum (der Bericht warnt).
- **Nur linear:** kleine Verformungen, kein Plastizieren, kein Beulen, keine Ermüdung, keine Wärme. Warnung bei Verschiebung > 1 % der Größe.
- **Kein Kontakt:** Baugruppen sind **verklebt** (gemeinsame Knoten). Ein Bolzen in der Bohrung haftet also an der Wand, Spiel, Reibung, Abheben und Vorspannung fehlen; die Bohrungsspannung ist eher optimistisch. Spiele kleiner als eine Zelle verschwinden.
- **Isotrope Kunststoffe:** gedruckte Teile sind in Wirklichkeit quer zu den Schichten deutlich schwächer; PLA & Co. sind nur Richtwerte.
- **Dünne Wände:** unter ca. 2,5 Zellen Wandstärke warnt das Tool und empfiehlt eine Voxelgröße.
- **Modal:** nur Eigenfrequenzen, keine Kreiselwirkung, Lagersteifigkeit nur als radiale Festhaltung; Massen von Zahnrädern o. Ä. müssen im Teil modelliert werden.

## In drei Befehlen ausprobieren

```bash
cargo build --release -p sculta-fem
target/release/sculta-fem run crates/sculta-fem/examples/shaft.sculta --mat c45 --voxel 1.0 \
  --fix-axes 'r>11&z>7&z<10:r' --fix-axes 'r>11&z>150&z<153:r' --fix-axes 'r<3&z<1:z' \
  --torque 'r<11&z>185:0,0,100' --torque 'r>14&z>59&z<81:0,0,-100' \
  --load 'r>14&z>59&z<81&x>1' --force -2000,0,0 --heatmap shaft_heatmap.png
# MCP-Server für den Agenten: in die MCP-Konfiguration eintragen
```

```json
{ "mcpServers": { "sculta-fem": { "command": "/ABSOLUTER/PFAD/target/release/sculta-fem", "args": ["mcp", "--root", "."] } } }
```

Für Eigenfrequenzen einfach `--modes 4` anhängen (ohne Lasten reicht `--fix …`), für Baugruppen `--part NAME:WERKSTOFF` mehrfach angeben. Details und alle Befehle: `contribute/sculta-fem.md` (§4) und `crates/sculta-fem/README.md`.

## Offene nächste Schritte

1. **Integration in den Haupt-`sculta-mcp`** hinter einem optionalen Feature (heute eigener Server `sculta-fem mcp`).
2. **WASM-Prüfung:** der Code vermeidet Threads auf `wasm32` und ist darauf ausgelegt, wurde aber nicht gebaut (Target nicht installiert); ebenso fehlt ein `clippy`-Lauf.
3. **Tetraeder (TET10) oder Cut-Cell-Korrektur** für schärfere Kerben ohne Treppenstufen.
4. **Kontakt** zwischen Baugruppenteilen (Bolzen in Bohrung, Spiel, Schraubenvorspannung).
5. **Ermüdungsnachweis nach DIN 743** (Kerbwirkung, Oberfläche, Größeneinfluss) auf den Spannungsergebnissen der Welle.
6. Lineares **Beulen**, Rotordynamik (Kreisel, Lagersteifigkeit, aufgesetzte Massen) für echte kritische Drehzahlen, orthotropes Druckmodell für FDM-Teile, mehrfädiger V-Zyklus.
