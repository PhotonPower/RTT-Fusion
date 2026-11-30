# Konzept: Plugin für KL-Interferometrie

Stand: 2026-11-30, Entwurf zur Entscheidung. „KL" ist hier als kurzkohärentes Licht gelesen
(Weißlicht-Interferometrie zur Topografiemessung, Linnik/Michelson/Mirau). Arbeitskürzel für
Plugin-Id und Blocktypen: `kli` (Name offen, siehe Abschnitt 9).

## 1 Anlass

Ein Weißlicht-Interferometer mit dem Objektiv DE 103 16 415 A1 (100x/0,95) lässt sich heute als
Workflow rechnen (`wli_linnik_de10316415.rttf`, siehe Abschnitt 10): Linnik mit
Köhler-Beleuchtung, 7 Quellpunkte, 9 Wellenlängen, z-Scan der Probe über `meta.sweep`, Kamerabild
und Korrelogramm der Bildmitte als Anzeigen. Geprüft mit rtt-fusion 0.6.0 und raytatouille 1.1.0
über die Python-Schnittstelle, nicht in der App.

Was fehlt, steht außerhalb der App in zwei Skripten:

- **Aufbau:** Das Linnik-System wurde von Hand per Skript aus der Objektivdatei erzeugt
  (Strahlteiler, zweites Objektiv, Köhler-Geometrie, Pfade).
- **Auswertung:** Die Höhenkarte entsteht in einem Skript aus dem Bildstapel des Sweeps. In der
  App gibt es nur das Korrelogramm eines Bildpunkts.

Dazu zwei Lücken im Unterbau:

- Der Sweep kennt als Maß nur Bildmitte, Maximum und Gesamtleistung.
- Die Anzeigen der App speichern Kurve und Bild, nicht den Bildstapel.

Eine dritte Lücke ist seit 0.6.1 geschlossen: Gewichte der Wellenlängen und Feldpunkte wirken auf
die Leistung der Kohärenzgruppen (#155). Die Beispieldatei stammt von davor und legt das Spektrum
noch in die Lage der Stützstellen (gleiche Leistungsanteile, alle Gewichte 1).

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
| Aufbau anlegen, Spektrum, Topografie, Scanplanung | neues Plugin, als Aktionen |
| Auswertung der Korrelogramme, Vergleich mit der Vorgabe | neues Plugin, als Blöcke |
| Strenge Probenmodelle (Gitter, Kanten) | bestehende Blöcke (`fg.grating`, später andere) |

Das Plugin enthält keinen eigenen optischen Löser. Es folgt ADR 0010 von Raytatouille Fusion:
eigener Prozess, eigene Blocktypen mit Präfix, Auswertung auf Anfrage der Engine, Daten als
`rtt_fusion.portdata`.

## 4 Blöcke

Alle Blöcke sind Datenblöcke (kein Licht). Eingang ist das Ergebnis eines Sweeps
(`meta.MetaResult`: z-Werte und ein `imaging.Image` je Wert); dieser Datentyp läuft schon durch
das Port-Daten-Format.

| Typ | Eingänge → Ausgänge | Inhalt |
|---|---|---|
| `kli.height_map` | Scan → Höhe, Güte | Höhe je Pixel aus dem Korrelogramm; Güte = Kontrast der Hüllkurve; ungültige Pixel markiert |
| `kli.correlogram` | Scan → Kurven | Signal und Hüllkurve eines Pixels oder gemittelten Bereichs, für `display.plot` |
| `kli.compare` | Höhe, Vorgabe → Abweichung, Kennzahlen | Differenzkarte, RMS, Spitze-Tal, Profilschnitt; Vorgabe aus der Probe des Workflows oder aus einer Datei |
| `kli.spectrum` | – → Spektrum | Spektrum aus Form (Gauß, LED, Schwarzkörper mit Filter) oder Datei; liefert Stützstellen und Gewichte |

Parameter von `kli.height_map`:

- `method`: `envelope_centroid` (Stand heute), `envelope_peak` (Parabel um das Maximum),
  `phase` (Frequenzbereich, Steigung und Phase am Schwerpunkt des Spektrums),
  `envelope_phase` (Hüllkurve für die Streifenordnung, Phase für den Feinwert)
- `threshold`: Anteil der Hüllkurve, der in den Schwerpunkt eingeht (heute 0,25 der Leistung)
- `min_contrast`: Güteschwelle (heute 0,5)
- `edge`: Pixel verwerfen, die nicht in jeder z-Stellung voll beleuchtet sind (heute ±5 %)
- `magnification`, `flip_x`: Umrechnung Kamera → Probe; Vorgabe aus dem Aufbau

## 5 Aktionen im Panel

| Aktion | Was geschieht |
|---|---|
| **Aufbau anlegen** | Aus einer Objektivdatei (`.rtt.json`) und einem Glaskatalog: Linnik, Michelson oder Mirau mit Köhler-Beleuchtung als Workflow mit zwei Ästen, Sweep und Anzeigen. Parameter: Brennweiten, Feldgröße, Beleuchtungs-NA, Zahl der Quellpunkte |
| **Spektrum setzen** | Schreibt Stützstellen und Gewichte in die Quelle des Workflows |
| **Topografie setzen** | Höhenkarte aus Datei oder Formel als `grid_sag` in den Probenspiegel; prüft Raster gegen Feldgröße |
| **Scan planen** | z-Bereich und Schrittweite aus Spektrum, NA und Höhenbereich der Probe; meldet Verletzungen der Abtastbedingung |
| **Auswerten** | Rechnet `kli.height_map` und `kli.compare`, zeigt Karte, Profil und Kennzahlen (Bild, Kurve, Tabelle) |
| **Exportieren** | Höhenkarte und Bildstapel als `.npz`; Flächenformat (z. B. X3P) später |

Regeln, die „Aufbau anlegen" einhalten muss (heute von Hand gefunden):

- Die Leuchtfeldblende ist die erste Fläche und steht in der vorderen Brennebene der
  Beleuchtungslinse; die Quelle (Feldwinkel) wird in die hintere Brennebene des Objektivs
  fokussiert. Steht die Blende an der Linse, wandert das beleuchtete Feld mit dem Quellpunkt aus
  dem Bild.
- Die Verbindung in die Kamera steht fest auf Strahlen (R), solange die Probe glatt ist.
- Quellpunkte flächengleich über die Beleuchtungsapertur verteilen.

## 6 Verfahren

Signal eines Pixels bei Probenstellung z und Höhe h, Summe über Wellenlängen und
Beleuchtungsrichtungen:

    I(z) = Σ w · [ I_R + I_M + 2·√(I_R·I_M) · cos( 4π·(z − h)·cos θ / λ + φ ) ]

- Streifenperiode in z: λ / (2·cos θ), mindestens λ_min / 2.
- Abtastbedingung: Schrittweite kleiner als λ_min / 4 (Beispiel: 50 nm bei λ_min = 464 nm).
- Scanbereich: Höhenbereich der Probe plus Breite der Hüllkurve auf beiden Seiten.
- Diskrete Wellenlängen wiederholen das Korrelogramm mit der Periode λ² / Δλ im Gangunterschied;
  der Scanbereich muss darunter bleiben („Scan planen" prüft das).

## 7 Voraussetzungen und Lücken

| Nr. | Lücke | Wo | Nötig für |
|---|---|---|---|
| V1 | Gewichte der Wellenlängen und Feldpunkte | RTT-Fusion #155 – erledigt in 0.6.1 | `kli.spectrum`, „Spektrum setzen" mit echten Gewichten |
| V2 | Datentyp oder Einheit für Höhenkarten: `imaging.Image` meint W/mm², `display.image` zeigt heute nur das | RTT-Fusion, CAD | Höhenkarte in einer Anzeige des Workflows |
| V3 | Bildstapel eines Sweeps liegt vollständig im Speicher (61 × 128² unkritisch, 500 × 1024² etwa 4 GB) | RTT-Fusion `meta.sweep` | große Scans; Abhilfe: Stapel als gemappte Datei |
| V4 | Quelle des Workflows hat keinen Dateneingang für ein Spektrum | RTT-Fusion `rtt.source` | Spektrum als Block statt als Aktion |
| V5 | Rechenzeit: 61 z-Werte × 63 Kohärenzgruppen ≈ 4 min bei 817 Strahlen | Backend | Kameraauflösung und Scanlänge realer Geräte |

V2 sollte vor Stufe K1 entschieden sein; V3 bis V5 begrenzen den Umfang, blockieren nicht.

## 8 Stufen und Referenzfälle

| Stufe | Inhalt | Abnahme |
|---|---|---|
| **K0** | V2 (Höhenkarte anzeigen); Beispieldatei auf gewichtete Wellenlängen umstellen (V1) | Tests in RTT-Fusion; Korrelogramm des Beispiels mit Gewichten gegen die geschlossene Form |
| **K1** | Plugin-Gerüst, `kli.height_map` (Hüllkurve), `kli.correlogram`, Aktion „Auswerten" | R1 bis R3 |
| **K2** | „Aufbau anlegen" (Linnik), „Topografie setzen", „Scan planen", `kli.compare` | Der erzeugte Workflow gleicht der Beispieldatei im Bildstapel; R4 |
| **K3** | Phasenauswertung (`phase`, `envelope_phase`), `kli.spectrum` | R5 |
| **K4** | Wellenoptische Proben: `fg.grating` als Probe, Felder an der Kamera; Kanteneffekte | R6 |
| **K5** | Michelson und Mirau, Kameramodell (Rauschen, Bittiefe), Scanfehler über `meta.replicates` | je Baustein |

Referenzfälle (Nummern in `docs/testfaelle.md` vergeben):

- **R1 Planspiegel:** Höhe 0 im ganzen gültigen Feld, Toleranz 1 nm.
- **R2 Gekippter Planspiegel:** Ebene mit vorgegebener Steigung, Steigung auf 1 %.
- **R3 Kuppe und Rille:** 200 nm hohe Gauß-Kuppe, 100 nm tiefe Rille (das heutige Beispiel).
  Stand heute mit Hüllkurven-Schwerpunkt: 6 nm RMS, Bereich −107 … 201 nm gegen −99 … 199 nm.
  Dieser Wert ist die Ausgangslage, an der sich die Phasenauswertung messen lässt.
- **R4 Einfarbig, ein Quellpunkt:** Streifenperiode λ/2 (275 nm bei 550 nm).
- **R5 Aperturkorrektur:** Streifenperiode λ/(2·cos θ) für einen Ring von Quellpunkten; die
  Phasenauswertung braucht diesen Faktor.
- **R6 Stufe:** Lamellengitter bekannter Tiefe als Probe, streng gerechnet; erwartet werden
  Überschwinger an den Kanten, die das Strahlenmodell nicht zeigt.

## 9 Offene Fragen

1. Name und Id des Plugins; eigenes Repository wie die anderen Löser oder im Ordner
   `python/plugins` der App?
2. Reicht in K2 der Linnik, oder ist ein anderer Typ (Mirau, Michelson) zuerst wichtiger?
3. Soll das Plugin auch Messdaten eines realen Geräts auswerten (Bildstapel aus Datei statt aus
   dem Sweep)? Dann wäre `kli.height_map` zugleich das Werkzeug für den Vergleich Messung – Modell.
4. Scan über die Probe (heute) oder über Referenzspiegel bzw. Objektiv, wie im realen Gerät?
5. V2: eigener Datentyp `height_map` (in `DATA_TYPES` schon vorgesehen) oder `Image` mit Einheit?

## 10 Vorhandenes Material

Liegt beim Maintainer, nicht in diesem Repository:

- `wli_linnik_de10316415.rttf` – Workflow des Linnik, rechnet ohne weitere Dateien
- `wli_linnik_de10316415.rtt.json` – das Raytatouille-System dazu
- `wli_auswertung.py` – Auswertung, Vorlage für `kli.height_map`
