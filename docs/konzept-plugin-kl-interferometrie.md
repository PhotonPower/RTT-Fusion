# Konzept: Plugin für KL-Interferometrie

Stand: 2026-11-30, Entwurf mit ersten Entscheidungen (Abschnitt 9). „KL" ist hier als kurzkohärentes
Licht gelesen (Weißlicht-Interferometrie zur Topografiemessung, Linnik/Michelson/Mirau).
Plugin-Id und Präfix der Blocktypen: `kli`. Das Plugin liegt in Raytatouille Fusion
(`python/plugins/kli`); in RTT-Fusion steht, was der Unterbau dafür braucht (Abschnitt 7).

## 1 Anlass

Ein Weißlicht-Interferometer mit dem Objektiv DE 103 16 415 A1 (100x/0,95) lässt sich heute als
Workflow rechnen (`wli_linnik_de10316415.rttf`, siehe Abschnitt 10): Linnik mit
Köhler-Beleuchtung, 7 Quellpunkte, 9 Wellenlängen, z-Scan der Probe über `meta.sweep`, Kamerabild
und Korrelogramm der Bildmitte als Anzeigen. Geprüft mit rtt-fusion 0.6.0 und raytatouille über
die Python-Schnittstelle, nicht in der App.

Was fehlt, steht außerhalb der App in zwei Skripten:

- **Aufbau:** Das Linnik-System wurde von Hand per Skript aus der Objektivdatei erzeugt
  (Strahlteiler, zweites Objektiv, Köhler-Geometrie, Pfade).
- **Auswertung:** Die Höhenkarte entsteht in einem Skript aus dem Bildstapel des Sweeps. In der
  App gibt es nur das Korrelogramm eines Bildpunkts.

Dazu Lücken im Unterbau:

- Der Sweep kennt als Maß nur Bildmitte, Maximum und Gesamtleistung.
- Die Anzeigen der App speichern Kurve und Bild, nicht den Bildstapel.

Seit 0.6.1 wirken die Gewichte der Wellenlängen und Feldpunkte auf die Leistung der
Kohärenzgruppen (#155). Die Beispieldatei stammt von davor und legt das Spektrum noch in die Lage
der Stützstellen (gleiche Leistungsanteile, alle Gewichte 1).

## 2 Ziel

Ein eigenes Plugin, mit dem ein kurzkohärentes Interferometer in der App vollständig bearbeitet
wird: Aufbau aus einem Objektiv anlegen, Spektrum und Probentopografie vorgeben, Scan planen,
Höhenkarte auswerten und gegen die Vorgabe vergleichen. Der digitale Zwilling beantwortet damit
die eigentliche Frage: welchen systematischen Fehler macht dieses Gerät an dieser Probe.

## 3 Abgrenzung

| Aufgabe | Wo |
|---|---|
| Optik rechnen (Strahlen, Felder, Spektren), Äste, Kohärenzgruppen | RTT-Fusion, Raytracer-Plugin – unverändert |
| Scan ausführen (ein Bild je z-Wert), Ergebnis-Cache | Workflow-Engine, `meta.sweep` – unverändert |
| Datentyp Höhenkarte und seine Anzeige | RTT-Fusion (`graph.heightmap`, `display.height_map`) |
| Aufbau anlegen, Spektrum, Topografie, Scanplanung | Plugin `kli`, als Aktionen |
| Auswertung der Korrelogramme, Vergleich mit der Vorgabe | Plugin `kli`, als Blöcke |
| Strenge Probenmodelle (Gitter, Kanten) | bestehende Blöcke (`fg.grating`, später andere) |

Das Plugin enthält keinen eigenen optischen Löser. Es folgt ADR 0010 von Raytatouille Fusion:
eigener Prozess, eigene Blocktypen mit Präfix, Auswertung auf Anfrage der Engine, Daten als
`rtt_fusion.portdata` – nur mit Datenklassen von RTT-Fusion (die Port-Daten lassen keine anderen
zu), also `HeightMap`, `imaging.Image` und `display.View`.

## 4 Blöcke

Alle Blöcke sind Datenblöcke (kein Licht). Eingang ist das Ergebnis eines Sweeps
(`meta.MetaResult`: z-Werte und ein `imaging.Image` je Wert); dieser Datentyp läuft schon durch
das Port-Daten-Format. Höhenkarten tragen den Datentyp `height_map` (Wert
`graph.heightmap.HeightMap`: Höhen in mm, NaN ohne Wert, Güte je Pixel) und werden mit
`display.height_map` in nm angezeigt.

| Typ | Eingänge → Ausgänge | Inhalt |
|---|---|---|
| `kli.height_map` | Scan → Höhe (`height_map`), Güte (Bild) | Höhe je Pixel aus dem Korrelogramm; Güte = Kontrast der Hüllkurve; ungültige Pixel NaN; auf Wunsch Höhenkarte und Bildstapel als `.npz` |
| `kli.correlogram` | Scan → Kurven | Signal und Hüllkurve eines Pixels oder gemittelten Bereichs, für `display.plot` |
| `kli.compare` | Höhe, Vorgabe → Abweichung (`height_map`), Profil (Kurven) | Differenzkarte ohne Kolben (auf Wunsch ohne Kippung), RMS und Spitze-Tal im Titel des Profils; Vorgabe aus der Probe des Workflows (von den Aktionen eingetragen) oder aus einer Datei |

Parameter von `kli.height_map`:

- `method`: `envelope_centroid` (Stand heute), `envelope_peak` (Parabel um das Maximum),
  `phase` (Frequenzbereich, Steigung und Phase am Schwerpunkt des Spektrums [wli-fda]),
  `envelope_phase` (Hüllkurve für die Streifenordnung, Phase für den Feinwert)
- `threshold`: Anteil der Spitze der Hüllkurve (Leistung), ab dem ein z-Wert in den Schwerpunkt
  eingeht (Vorgabe 0,25)
- `min_contrast`: Güteschwelle (Vorgabe 0,5)
- `edge`: Pixel verwerfen, deren Gleichanteil im Scan um mehr als diesen Anteil schwankt, also
  nicht in jeder z-Stellung voll beleuchtet sind (Vorgabe 0,05)
- `magnification` (mit Vorzeichen: negativ für ein umgekehrtes Bild), `flip_x`: Umrechnung
  Kamera → Probe
- `sign`: Höhe zum Licht hin (−Pfeilhöhe, also +z der Nullstellung, Vorgabe – bei den Spiegeln von
  Raytatouille zeigt die z-Achse mit dem einfallenden Licht, eine Kuppe zum Objektiv hat negative
  Pfeilhöhe, wie im Beispiel) oder die Pfeilhöhe selbst

Ein Block `kli.spectrum` folgt erst mit V4 (Dateneingang der Quelle); bis dahin setzt die Aktion
„Spektrum setzen" Stützstellen und Gewichte direkt in die Quelle.

## 5 Aktionen im Panel

| Aktion | Was geschieht |
|---|---|
| **Aufbau anlegen** | Aus einer Objektivdatei (`.rtt.json`) und einem Glaskatalog: Linnik, Michelson oder Mirau mit Köhler-Beleuchtung als Workflow mit zwei Ästen, Sweep und Anzeigen. Parameter: Brennweiten, Feldgröße, Beleuchtungs-NA, Zahl der Quellpunkte |
| **Spektrum setzen** | Schreibt Stützstellen (gleichabständig in der Wellenzahl, Abschnitt 6) und Gewichte in die Quelle des Workflows |
| **Topografie setzen** | Höhenkarte aus Datei oder Form als `grid_sag` in den Probenspiegel; trägt sie als Vorgabe in `kli.compare` ein; prüft Raster gegen Feldgröße |
| **Scan planen** | z-Bereich und Schrittweite aus Spektrum, NA und Höhenbereich der Probe; meldet Verletzungen der Abtastbedingung und der Wiederholperiode und setzt die Werte des Sweeps |
| **Auswertung anlegen** (Kontextmenü des Sweeps) | Hängt `kli.height_map`, `kli.correlogram`, `kli.compare` und ihre Anzeigen an den Sweep; *Run workflow* zeigt dann Karte, Profil und Kennzahlen |
| **Exportieren** | Höhenkarte und Bildstapel als `.npz` (Parameter `file` von `kli.height_map`); Flächenformat (z. B. X3P) später |

Regeln, die „Aufbau anlegen" einhalten muss (heute von Hand gefunden):

- Die Leuchtfeldblende ist die erste Fläche und steht in der vorderen Brennebene der
  Beleuchtungslinse; die Quelle (Feldwinkel) wird in die hintere Brennebene des Objektivs
  fokussiert. Steht die Blende an der Linse, wandert das beleuchtete Feld mit dem Quellpunkt aus
  dem Bild.
- Die Verbindung in die Kamera steht fest auf Strahlen (R), solange die Probe glatt ist.
- Quellpunkte flächengleich über die Beleuchtungsapertur verteilen.

## 6 Verfahren

Signal eines Pixels bei Probenstellung z und Höhe h, Summe über Wellenlängen und
Beleuchtungsrichtungen (Zweistrahlinterferenz; mit Apertur nach [wli-signal]):

    I(z) = Σ w · [ I_R + I_M + 2·√(I_R·I_M) · cos( 4π·(z − h)·cos θ / λ + φ ) ]

- φ enthält den Phasensprung bei der Reflexion an Probe und Referenz. Er hängt vom Material und
  von der Wellenlänge ab: Die Hüllkurve merkt davon wenig, die Phasenauswertung misst ihn als
  Höhenversatz (an einem Übergang Metall–Glas in der Größenordnung 10 nm und mehr). Ein Referenzfall dafür gehört zu KLI-3.
- Streifenperiode in z: λ / (2·cos θ), mindestens λ_min / 2.
- Abtastbedingung (Nyquist für die kürzeste Periode): Schrittweite kleiner als λ_min / 4
  (Beispiel: 50 nm bei λ_min = 464 nm, Grenze 116 nm).
- Scanbereich: Höhenbereich der Probe plus Breite der Hüllkurve auf beiden Seiten.
- Diskrete Wellenlängen wiederholen das Korrelogramm. Liegen die Stützstellen gleichabständig in
  der Wellenzahl σ = 1/λ (Abstand Δσ), ist das Korrelogramm exakt periodisch mit 1/Δσ im
  Gangunterschied, also mit **1 / (2·Δσ) in z** (der Gangunterschied ist bei Reflexion 2z);
  näherungsweise λ² / (2·Δλ). Der Scanbereich muss darunter bleiben („Scan planen" prüft das).
  Gleichabständig in λ gewählte Stützstellen wiederholen nicht exakt, sondern zerfließen –
  deshalb legt „Spektrum setzen" sie gleichabständig in σ und trägt das Spektrum über die Gewichte
  ein.
- Phasenauswertung im Frequenzbereich [wli-fda]: Fourier-Transformation des Korrelogramms ohne
  Gleichanteil; die Phase ist φ(q) ≈ −q·h + φ₀ über das Band; Steigung → Gruppenhöhe
  (Hüllkurve), Phase am Schwerpunkt q₀ → Feinwert, Streifenordnung aus der Gruppenhöhe. Weil q
  aus den Daten selbst kommt (die Streifenfrequenz enthält schon cos θ), braucht diese Auswertung
  keinen eigenen Aperturfaktor; eine Auswertung mit der nominellen Wellenlänge bräuchte ihn
  (Fall e in Abschnitt 8).

## 7 Voraussetzungen und Lücken

| Nr. | Lücke | Wo | Nötig für |
|---|---|---|---|
| V1 | Gewichte der Wellenlängen und Feldpunkte | RTT-Fusion #155 – erledigt in 0.6.1 | „Spektrum setzen" mit echten Gewichten |
| V2 | Datentyp für Höhenkarten (`imaging.Image` meint W/mm²) | RTT-Fusion: `graph.heightmap.HeightMap`, `display.height_map` – umgesetzt (W105–W107) | Höhenkarte in einer Anzeige des Workflows |
| V3 | Bildstapel eines Sweeps liegt vollständig im Speicher (61 × 128² unkritisch, 500 × 1024² etwa 4 GB) | RTT-Fusion `meta.sweep` | große Scans; Abhilfe: Stapel als gemappte Datei |
| V4 | Quelle des Workflows hat keinen Dateneingang für ein Spektrum | RTT-Fusion `rtt.source` | Spektrum als Block (`kli.spectrum`) statt als Aktion |
| V5 | Rechenzeit: 61 z-Werte × 63 Kohärenzgruppen ≈ 4 min bei 817 Strahlen | Backend | Kameraauflösung und Scanlänge realer Geräte |

V3 bis V5 begrenzen den Umfang, blockieren nicht.

## 8 Stufen und Referenzfälle

Die Stufen heißen KLI-0 bis KLI-5 (K1–K9 sind in RTT-Fusion Pilotfälle, R0–R36 Stufen der
Roadmap). Die Referenzfälle a–f bekommen ihre Nummern mit den Tests.

| Stufe | Inhalt | Abnahme |
|---|---|---|
| **KLI-0** | V2 (Höhenkarte anzeigen); Beispieldatei auf gewichtete Wellenlängen umstellen (V1) | Tests in RTT-Fusion (W105–W107); Korrelogramm des Beispiels mit Gewichten gegen die geschlossene Form |
| **KLI-1** | Plugin-Gerüst, `kli.height_map` (Hüllkurve), `kli.correlogram`, Aktion „Auswertung anlegen" | a bis c |
| **KLI-2** | „Aufbau anlegen" (Linnik), „Topografie setzen", „Scan planen", `kli.compare` | Der erzeugte Workflow gleicht der Beispieldatei im Bildstapel; d |
| **KLI-3** | Phasenauswertung (`phase`, `envelope_phase`), „Spektrum setzen"; Phasensprung bei der Reflexion | e |
| **KLI-4** | Wellenoptische Proben: `fg.grating` als Probe, Felder an der Kamera; Kanteneffekte | f |
| **KLI-5** | Michelson und Mirau, Kameramodell (Rauschen, Bittiefe), Scanfehler über `meta.replicates`, Messdaten eines realen Geräts (Bildstapel aus Datei) | je Baustein |
| **KLI-U** | Messunsicherheit über das Feld: `kli.uncertainty` (Monte Carlo von Kamera, Scan, Quelle auf dem Bildstapel), `kli.sensitivity` (optische Toleranzen als Sweep um den Scan, W108), Aktionen „Add uncertainty“ und „Compute sensitivities“ | Kamerarauschen gegen die Cramér-Rao-Schranke; Jitter linear; Sensitivität eines bekannten Gradienten; Kippung des Referenzspiegels: ∂h/∂α = Abstand von der Achse |

Referenzfälle:

- **a Planspiegel:** Höhe 0 im ganzen gültigen Feld, Toleranz 1 nm.
- **b Gekippter Planspiegel:** Ebene mit vorgegebener Steigung, Steigung auf 1 %.
- **c Kuppe und Rille:** 200 nm hohe Gauß-Kuppe, 100 nm tiefe Rille (das heutige Beispiel).
  Stand mit Hüllkurven-Schwerpunkt und rtt-fusion 0.6.0 (vor den Gewichten): 6 nm RMS, Bereich
  −107 … 201 nm gegen −99 … 199 nm. Dieser Wert ist die Ausgangslage, an der sich die
  Phasenauswertung messen lässt; er ist mit 0.6.1 und gewichteten Wellenlängen neu zu bestimmen.
- **d Einfarbig, ein Quellpunkt:** Streifenperiode λ/2 (275 nm bei 550 nm).
- **e Aperturkorrektur:** Streifenperiode λ/(2·cos θ) für einen Ring von Quellpunkten; die
  Phasenauswertung im Frequenzbereich trifft die Höhe ohne Faktor, die mit nomineller Wellenlänge
  nur mit ihm.
- **f Stufe:** Lamellengitter bekannter Tiefe als Probe, streng gerechnet; erwartet werden
  Überschwinger an den Kanten, die das Strahlenmodell nicht zeigt.

## 8a Messunsicherheit (KLI-U)

Zwei Schichten, je Pixel zusammengeführt (Wurzel aus der Summe der Quadrate):

- **Zufällige Beiträge der Messung** ändern nur Bilder oder Stellungen, nicht die Optik: Monte Carlo
  (GUM, Supplement 1) auf dem einmal gerechneten Bildstapel – Kamera (Schrotrauschen, Auslese,
  Quantisierung), Scan (Jitter, Piezo-Bogen), Quelle (Schwankung, Drift). Scanfehler exakt durch
  Fourier-Interpolation des bandbegrenzten Streifenanteils an die wahren Stellungen.
- **Optische Toleranzen** ändern die Optik: je Toleranz ein äußerer Sweep der Pose um den z-Scan
  (ein Meta-Block um einen Meta-Block, W108), ∂h/∂p je Pixel aus einer Geraden durch die Höhen,
  Beitrag |∂h/∂p| u(p); zwei Scans je Toleranz.

Neben Median und 95-%-Wert zählt die räumliche Korrelation: Kamerarauschen ist von Pixel zu Pixel
unabhängig, Scanfehler treffen alle Pixel gleicher Höhe gleich (sie folgen der Topografie und gehen
voll in Stufenhöhen ein). Am Linnik des Beispiels (Phase, 12 bit, 10 000 e⁻, Jitter 1 nm): 0,44 nm,
kleiner als die Modellabweichung von 1,0 nm RMS.

## 9 Fragen und Entscheidungen

1. **Entschieden:** Plugin-Id `kli`, Plugin im Ordner `python/plugins` der App (wie der Path
   Tracer: kein eigener Löser, also kein eigenes Repository); Name in der App „White-light
   interferometry".
2. Offen: Reicht in KLI-2 der Linnik, oder ist ein anderer Typ (Mirau, Michelson) zuerst wichtiger?
3. **Entschieden:** Ja, Messdaten eines realen Geräts werden ausgewertet (KLI-5: Bildstapel aus
   Datei statt aus dem Sweep); `kli.height_map` ist damit zugleich das Werkzeug für den Vergleich
   Messung – Modell. Die Auswertung arbeitet deshalb nur auf dem Bildstapel und den z-Werten.
4. Offen: Scan über die Probe (heute) oder über Referenzspiegel bzw. Objektiv, wie im realen Gerät?
5. **Entschieden:** eigener Datentyp `height_map` (V2), nicht `Image` mit Einheit – `Image` steht
   überall für W/mm².

## 10 Vorhandenes Material

Liegt beim Maintainer, nicht in diesem Repository:

- `wli_linnik_de10316415.rttf` – Workflow des Linnik, rechnet ohne weitere Dateien
- `wli_linnik_de10316415.rtt.json` – das Raytatouille-System dazu
- `wli_auswertung.py` – Auswertung, Vorlage für `kli.height_map`

## Quellen

[wli-signal] und [wli-fda] stehen in `docs/quellen.md`.
