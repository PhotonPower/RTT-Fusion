# Changelog

Format nach [Keep a Changelog](https://keepachangelog.com/de/1.1.0/), Versionen nach SemVer.

## [Unreleased]

## [0.13.0] - 2026-12-03

### Neu

- **Phase der Thermoreflexion** (#177, Stufe 2): `rtt.mirror` hat den Parameter
  `thermoreflectance_phase` C_φ (rad/K). Mit der Temperaturkarte am Eingang `temperature` wird der
  Reflexionskoeffizient r zu r e^(iC_φ ΔT) am Auftreffpunkt jedes reflektierten Strahls –
  zusammen mit C_TR die komplexe Thermoreflexion d(ln r)/dT = C_TR/2 + i C_φ (Metalle, Schichten).
  Die Phase ist bei jeder Wellenlänge dieselbe (als optischer Weg C_φ ΔT λ/(2π) je Strahl): Sie
  verschiebt die Streifen wie eine Höhe, aber nicht die Einhüllende eines Weißlicht-Korrelogramms
  – bei senkrechtem Einfall die scheinbare Höhe −C_φ ΔT λ/(4π n). Gilt für ganze Pfade,
  knotenweise, Felder (H) und Spektren (S), nur im System der eigenen Quelle. Tests TR7–TR9:
  gleichmäßiges ΔT verschiebt die Phase der Phasenschiebung um genau −C_φ ΔT (≤ 8e-10 rad, auch
  bei 0,5 µm und mit C_TR zusammen), Kontrast und Bild jedes Arms bleiben; ein Gauß-Profil kommt
  aus der Phasenkarte zurück (6,1e-3 der Spitze, Schranke 7,1e-3). Intern nimmt `Effects.opl` die
  Vakuumwellenlänge.
- **Gauß-Strahl je Quelle** (#176): `rtt.source` hat den Parameter `gaussian_waist` (Gauß-
  Beleuchtung exp(−ρ²/w²), w relativ zum Pupillenradius). Er gilt nur für das System dieser
  Quelle und geht dem gemeinsamen `shared["gaussian_waist"]` vor; 0 lässt die gemeinsame
  Einstellung gelten (Vorgabe gleichmäßig). So steht ein Gauß-Heizlaser neben einer gleichmäßig
  ausgeleuchteten Kamera – vorher formte die gemeinsame Taille beide. Test: das Heizbild mit der
  eigenen Taille gleich dem mit der gemeinsamen, die Kamera daneben unverändert (ganze Pfade und
  knotenweise, bitgleich bis 1e-12).
- **Faserende als ausgedehnte Quelle** (#205, aus #176): `rtt.source` mit `fibre_core_radius`
  a > 0 macht jeden Feldpunkt seines Systems zur Mitte einer Faserstirn in der Objektebene
  (endliches Objekt, Faserachse +z): Strahlen mit eigenem Startort, gleichverteilt im Kern, und
  Richtungskosinus gleichverteilt in der Scheibe NA/n (`fibre_na`; gleichmäßig gefüllte
  Multimodefaser, Leuchtdichte konstant), `fibre_rays` je Feldpunkt und Wellenlänge, verwürfelte
  Sobol-Folge mit festem Startwert. Der Detektor gibt dann die inkohärente Bestrahlungsstärke aus
  den Treffern (`raytatouille.analysis.irradiance_map`, Raytatouille #379) auf seinem Raster;
  Leistung wie bei Punktquellen π w_Feld w_λ. Nur ganze Pfade, kein Feld (H); ein Hinweis, wenn
  weniger als 100 Strahlen je beleuchtetem Pixel ankommen. Feldpunkte als Faser taugten nicht:
  das scharfe Bild eines Feldpunkts ist im kohärenten Strahlbild leer. Tests E1–E3: Kern 1:1
  abgebildet = Top-Hat 1/a² (1,8e-4), Freiraum P cos⁴θ/(π NA² z²) (2,3e-5), als Heizbild von
  `hpfem.thermoelastic` die absorbierte Leistung A · P.

## [0.12.1] - 2026-12-03

### Neu

- **Gefüllter Lunker in `hpfem.thermoelastic`** (#187): Ein Eintrag in `defects` nimmt die
  Stoffwerte einer Füllung – `conductivity` (W/(m K); 0: leer wie bisher) und `heat_capacity`
  (ρc, für modulierte Heizung). Die Zellen des Hohlraums bleiben dann im Netz, leiten Wärme mit
  der Füllung und sind mechanisch ein sehr weicher Festkörper (1e-6 des kleinsten Schichtmoduls,
  ν = 0, α = 0). Für eine Ablösung (enger Luftspalt) war die Wärmeisolation des leeren Lunkers
  deutlich zu stark. R-V1: Luftspalt als ebener Wärmewiderstand auf 5e-5; R-V2–R-V4: Grenzfälle
  leer, Schichtfüllung und Weichheit. Im Dilatometerfall (Epoxid auf Aluminium) nimmt Luft dem
  Lunker 41 % der Zusatzerwärmung, aber nur 28 % der Zusatzhebung.

### Geändert

- **Fresnel-Regel je Pixel** (offen aus #196): Ob die Pfade einer Kohärenzgruppe skalar
  interferieren dürfen, prüft die Regel jetzt, wenn der Vergleich mit dem ersten Strahl scheitert,
  je Pixel – jeder Strahl gegen den nächsten Strahl jedes anderen Pfads am Detektor, also die
  Strahlen, die dort interferieren. Zwei gleiche Arme mit brechenden Linsen (Linnik mit echten
  Objektiven; s und p werden schräg verschieden durchgelassen) laufen so wieder skalar statt
  polarisiert, zum halben Aufwand. F5: Michelson mit derselben Glaslinse in jedem Arm – eine
  skalare Gruppe, Abweichung vom polarisierten Bild nur die Interpolation des Strahlbilds
  (1,2e-5 der Spitze bei 16 Ringen, fallend mit dem Strahlabstand zum Quadrat).

### Tests

- **Totalreflexion** (F6, offen aus #196): Ein Mach-Zehnder mit einem 90°-Umlenkprisma, dessen
  Hypotenuse totalreflektiert, gegen dasselbe Prisma mit idealem Spiegel: Streifenterm-Verhältnis
  (r_p − r_s)/2 nach Byrnes A auf 5e-12 (N-BK7 und n = 1,8, ganze Pfade und knotenweise).

## [0.12.0] - 2026-12-02

### Neu

- **`hpfem.bonded_part` mit Schrumpfkarte:** Der neue Eingang `shrinkage` nimmt ein Bild des
  Schrumpfs s der Klebschicht auf (etwa den Ausgang von `material.curing`) und ersetzt ihren
  Parameter durch das Profil um die Achse des Bauteils (BP4: gleichförmige Karte = Parameter auf
  1e-9; Überlagerung von Scheibe und Rest auf 1e-9).
- **Probe als Schichtsystem** (#175, Stufe L2): Eine durchsichtige Schicht auf einem Substrat ist
  im Messarm ein Raytatouille-Element `lens` mit den Grenzflächen als Flächen (von oben nach
  unten) und Schicht und Substrat als Materialien – importiert ein Block `rtt.section`. Die zwei
  Reflexe sind explizite Pfade des Systems und interferieren miteinander und mit dem
  Referenzarm: Oberseite `{S1 reflect}`, Umlauf durch die Schicht
  `{S1 refract, S2 reflect, S1 refract}`; mit der Fresnel-Wechselwirkung gewichtet Raytatouille
  sie mit den Reflexions- und Transmissionsgraden der Brechzahlen (Metall als `CONST:n,k`).
  Mehrfachreflexe nur als weitere Pfade, sonst vernachlässigt; keine Airy-Summe. Neue Eingänge an
  `rtt.section`: `interfaces` (neuer Datentyp `height_maps`, eine Liste von Höhenkarten von oben
  nach unten; Karte k liegt wie die Höhenkarte von #173 auf Fläche k, Sag −h) und `index_path`
  (`height_map`, mm: der Weg durch die Brechzahländerung der Schichten, einfacher Durchgang),
  dazu die Parameter `height_offset`, `height_outside` und `layer_bottom` (die Fläche unter den
  Schichten, Vorgabe die zweite). Der Weg kommt je Durchgang durch die Schichten einmal auf den
  OPL eines Strahls, gezählt an der unteren Fläche (Ankunft von oben, Abgang nach oben): ein
  Reflex dort bekommt 2 Δ_n, der Reflex an der Oberseite nichts. Gilt für ganze Pfade,
  knotenweise, Felder (H) und Spektren (S), auch auf Pfaden mit ersetztem Block, nur im System
  der eigenen Quelle (#176); die Karten gehen über die Abhängigkeiten in den Cache-Schlüssel ein.
  Die Dickenänderung trägt die Geometrie (die verschobenen Grenzflächen), die Brechzahländerung
  der neue Eingang – so zählt nichts doppelt. Tests L2a–L2e: gleichmäßige Karten wie verschobene
  Flächen, je Fläche (≤ 5,1e-10); Weißlicht-Korrelogramme einer 4-µm-BK7-Schicht im Abstand n_g d
  (Gruppenindex aus der Sellmeier-Formel, 2,0 nm Abweichung, davon 1,7 nm durch Raytatouilles
  Umrechnung der Katalogbrechzahl auf Vakuum; n d läge 95 nm daneben); gleichmäßiges Δ_n
  verschiebt den unteren Reflex um 2 k Δ_n (wie der Referenzarm um 2 Δ_n kürzer, ≤ 7,3e-10,
  ganze Pfade, knotenweise, H, durchsichtiges Substrat) und lässt den oberen bitgleich; frei
  dehnbare Platte: OPL-Differenz der Reflexe ändert sich um 2 d (n α + dn/dT) ΔT (Herleitung in
  `docs/testfaelle.md`, 6e-15 mm); ohne Verbindung bitgleich; eine zweite Quelle unberührt.
- `hpfem.thermoelastic`: neuer Ausgang `index_path`, der Brechzahlanteil von `optical_path`,
  ∫ (dn/dT) ΔT dz (mm), für den Eingang `index_path` der Schichtprobe.

### Geändert

- `hpfem.thermoelastic`: der Ausgang `interfaces` hat jetzt den Datentyp `height_maps` (statt
  `result`), damit er direkt an den Eingang `interfaces` der Schichtprobe passt.

### Behoben

- **Phase der Fresnel-Koeffizienten im Strahlbild ganzer Pfade** (R, ohne ersetzten Block): Ein
  Strahl trug die Amplitude √Gewicht ohne die Phase der Reflexionen und Brechungen – die Reflexion
  an einem Metall (`CONST:n,k`), das Vorzeichen einer inneren gegen eine äußere Reflexion, eine
  Totalreflexion fehlten; knotenweise und als Feld (H) trägt die Polarisationsmatrix sie. Erreichen
  mehrere Pfade einer Quelle den Detektor, rechnet Raytatouille sie jetzt mit Polarisation, und
  das Bild ist wie knotenweise die inkohärente Summe zweier Eingangspolarisationen
  (Schlüssel 0 und 1). Nur wenn die Polarisationsmatrizen aller Strahlen einer Kohärenzgruppe bis
  auf einen positiven Faktor gleich sind (|1 − γ| ≤ 2,5e-6, γ das normierte Frobenius-Produkt;
  ideale Spiegel und Teiler, auch leicht gekippt), bleibt das skalare Bild: es ist dann dasselbe,
  bei halber Rechenzeit. Ein einzelner Pfad bleibt skalar (exakt). Betroffen ist z. B. die
  Schichtprobe auf Metall (#175 L2): am Bildmittelpunkt (8 Ringe, 32 × 24 Pixel) Pfad `layer` mit
  Referenzarm 0,1342 ganze Pfade gegen 0,1147 knotenweise, jetzt gleich (1,2e-10). Kosten:
  Michelson mit Metallprobe (30 Ringe, 256²) 83 → 158 ms, idealer Michelson unverändert (77 ms).
  Tests F1–F4 (`test_fresnel_phase.py`): Streifenphase einer Metallprobe gegen die Fresnel-Formel
  r = (1 − ñ)/(1 + ñ) (Aluminium 0,276 rad, Gold 0,570 rad gegen n = 1,5; ≤ 3,5e-11 rad ganze
  Pfade und knotenweise, 2,0e-10 rad als Feld), innere gegen äußere Reflexion π, Schichtprobe
  ganze Pfade = knotenweise, die Regel.
- `section_to_group` an einem Abschnitt einer weiteren Lichtquelle (#176): Die inneren Blöcke
  gehören jetzt zum System des Abschnitts (`rtt_source`), der Rest seines Baums geht an dessen
  Quelle – vorher landete beides beim ersten System. Auch am ersten System neben einer weiteren
  Quelle wird die richtige Quelle gewählt.
- Der Eingang `shrinkage` von `hpfem.thermoelastic` und `hpfem.bonded_part` lehnt Bilder mit
  einer Einheit ab (Elektronen, Digitalwerte einer Kamera); erlaubt sind Bilder ohne Einheit oder
  mit "1".


## [0.11.0] - 2026-12-01

### Neu

- **Thermoreflexion am Spiegel** (#177, Stufe 1): Die Temperatur der Probe ändert ihren
  Reflexionsgrad, R = R₀ (1 + C_TR ΔT) (ΔR/R = C_TR ΔT, Übersicht Farzaneh et al. 2009). Damit
  lässt sich der Temperaturkanal eines Mikro-Dilatometers mit derselben Kamera simulieren und sein
  Übersprechen auf die Höhenmessung prüfen. Neuer Datentyp `temperature_map`
  (`graph.thermoreflectance.TemperatureMap`: ΔT in K auf einem Raster, Ausdehnung in mm) – bewusst
  nicht `height_map` mit Einheit, damit eine Temperatur nicht versehentlich als Höhe in mm auf eine
  Fläche gelegt wird; `hpfem.thermoelastic` und `hpfem.bonded_part` geben ihn als neuen Ausgang
  `temperature_map` aus (der Ausgang `temperature` bleibt als Ansicht). `rtt.mirror` hat den
  Dateneingang `temperature` und den Parameter `thermoreflectance` (C_TR in 1/K, Vorgabe 0: aus).
  Jeder Strahl, der an der Fläche reflektiert wird, bekommt den Amplitudenfaktor √(1 + C_TR ΔT) an
  seinem Auftreffpunkt (lokale Flächenkoordinaten wie die Höhenkarte, dieselbe Verschiebung
  `height_offset`; außerhalb der Karte ΔT = 0). Nur der Betrag ändert sich, nicht die Phase; eine
  temperaturabhängige Phase der Reflexion ist Stufe 2. C_TR hängt nicht von Einfallswinkel,
  Polarisation und Wellenlänge ab. Gilt für ganze Pfade, knotenweise, Felder (H) und Spektren (S),
  auch auf Pfaden mit ersetztem Block, und nur im System der eigenen Quelle (#176). Die Karte geht
  über die Abhängigkeiten des Spiegels in den Schlüssel des Caches ein; bei modulierter Heizung
  wirkt die verbundene Amplitude als statische Änderung. Karten mit Lücken (NaN) und
  1 + C_TR ΔT < 0 werden abgelehnt (`exec.param`). Tests TR1–TR6: gleichmäßiges ΔT skaliert das
  Kamerabild um genau 1 + C_TR ΔT (Strahlen, knotenweise, Felder: ≤ 2e-15); ein Gauß-Profil kommt
  aus (heiß − kalt)/(kalt · C_TR) zurück (6,1e-3 der Spitze, Schranke der linearen Interpolation
  7,1e-3); im Michelson ändert eine reine Reflexionsänderung den Kontrast wie
  2 √(I₁ I₂)/(I₁ + I₂) (1,8e-10), nicht die Phase (3e-14 rad, auch mit Höhenkarte); ohne Verbindung
  oder mit C_TR = 0 bitgleich; eine zweite Quelle bleibt unberührt.
- **Block `material.curing`** (#178, Stufe S2): ein Härtungsmodell vom Härtungslicht zum Schrumpf
  eines lichthärtenden Polymers (Klebstoff, Lack, Druckharz), punktweise auf dem Raster des
  Eingangsbilds `irradiance` (Bestrahlungsstärke auf der Probe, W/mm²). Dosis D = E t in mJ/cm²
  (`exposure_s`), Umsatz erster Ordnung p = p_max (1 − exp(−(D − D₀)/D_c)) oberhalb der
  Schwellendosis D₀ (`characteristic_dose_mj_cm2`, `threshold_dose_mj_cm2`, `max_conversion`),
  linearer freier Schrumpf linear im Umsatz s = s_max p/p_max (`final_shrinkage`, linear oder als
  Volumenschrumpf S_V = 3 s_max, `shrinkage_kind`). Reziprok als Vorgabe (nur E t zählt, wie bei
  Lewoczko-Adamczyk et al. 2017 laut #178); `intensity_exponent` a ≠ 1 mit
  `reference_irradiance_mw_cm2` gibt die wirksame Dosis E_ref (E/E_ref)^a t. Ausgänge
  `conversion` und `shrinkage` (Bilder mit `unit` „1“; `shrinkage` passt an den Eingang
  `shrinkage` von `hpfem.thermoelastic`) und `report` (Bestrahlungsstärke, Dosis, Umsatz und
  Schrumpf min/Mittel/max, Anteil unter der Schwelle, Belichtung bis 95 % von p_max am Maximum).
  Ein Formmodell mit Annahmen, keine Stoffdaten; nicht enthalten: Abschwächung in der Tiefe,
  Sauerstoffinhibierung, Nachhärtung, Wärme, der Übergang flüssig → fest (Verschiebungen
  brauchbar, Spannungen überschätzt). Zeitverlauf als Sweep über `exposure_s`. Tests CU1–CU6:
  gleiche Dosis bei 10, 100 und 1000 mW/cm² gleich (1e-12), Karte punktweise wie die geschlossene
  Form (1e-12), Grenzen (Dosis 0 → 0, große Dosis → p_max, s_max), im Graphen hinter
  `optics.detector`, und über den Eingang `shrinkage` von `hpfem.thermoelastic` wie der
  gleichmäßige Parameter (7e-15; R-S1 auf 4,5e-3).

### Behoben

- Knotenweise Ausführung mit einer Höhenkarte am Spiegel (#173): Der Block versuchte, die Karte
  am Eingang `height` als Licht weiterzureichen (TypeError); Raytatouille-Blöcke übergehen ihre
  Dateneingänge `height` und `temperature` jetzt dabei. Test: knotenweise = ganze Pfade mit Höhen-
  und Temperaturkarte (1e-7; ohne Höhenkarte 1e-9).

## [0.10.0] - 2026-12-01

### Neu

- **Zweite Lichtquelle im Workflow** (#176, Entwurf a): `add_raytatouille(model, system,
  prefix)` importiert ein weiteres Raytatouille-System in ein Modell – etwa den Heizlaser eines
  Dilatometers (808 nm, eigenes Objekt, eigene Wellenlängen und Felder) neben der Beleuchtung der
  Kamera. Alle Kennungen des zweiten Systems (Blöcke, Ports, Sockets, Durchgänge, Äste, Pfade)
  bekommen das Präfix, jeder seiner Blöcke den Parameter `rtt_source` mit der Kennung seiner
  Quelle; die Blöcke des ersten Systems bleiben unmarkiert. Elemente, die beide Strahlengänge
  durchlaufen (Dichroit, Objektiv), stehen in beiden Systemen als eigene Blöcke; ein Detektor
  gehört zu einem System und bildet das Licht seiner Quelle ab – ein Detektor in der Probenebene
  des Heizpfads liefert so das Bild für den Eingang `heating` von `hpfem.thermoelastic`. Das
  Backend rechnet jeden Block im System seiner Quelle (eigene Systeme, Caches, Verschiebungen,
  Posen und Antriebe: Flächen-Ids und Orte im Baum dürfen sich zwischen den Systemen wiederholen);
  die Kohärenzgruppen einer weiteren Quelle tragen ihre Kennung, Licht zweier Quellen interferiert
  nie. `system_from_model`/`system_from_graph` nehmen `source` (None: das erste System);
  `rtt_source` bleibt beim Ersetzen eines Blocks erhalten (`validate.CARRIED`). Mit einer Quelle
  rechnet alles wie bisher (Schlüssel `source`, dieselben Caches). Tests W109–W113: jeder
  Detektor = sein System allein (bitgleich, beide Importreihenfolgen), Bewegungen bleiben in
  ihrem System, inkohärente Summe zweier Quellen, Gauß-Heizstrahl analytisch (Leistung auf
  1,3e−3) und als Heizbild von `hpfem.thermoelastic` wie der Gauß-Fleck aus den Parametern (auf
  1,2 %), Gitter als Probe im zweiten System.

- **Block `hpfem.bonded_part`** (#179, Stufe B1): ein gefügtes Bauteil – Zylinder (`part`:
  Radius, Höhe, Stoffwerte) auf einer Klebschicht (`adhesive`: Dicke, Radius, Stoffwerte,
  Schrumpf) auf dem Substrat (`substrate`, Halbraum) –, achsensymmetrisch mit hp-FEM über denselben
  Adapter wie `hpfem.thermoelastic`: Dessen Schichten können jetzt an einem Radius enden
  (`radii`); die Zellen außerhalb fehlen im Netz, Bauteilmantel, Schichtrand und Substratoberseite
  daneben sind adiabatisch und spannungsfrei, das Netz ist zu Rändern und Grenzflächen hin
  abgestuft. Lasten: Heizung auf der Oberseite des Bauteils (Eingang `heating` oder Gauß-Fleck,
  stationär oder moduliert), Schrumpf der Klebschicht (#178 S1) und eine gleichmäßige
  Temperaturänderung der ganzen Anordnung gegenüber dem spannungsfreien Zustand
  (`temperature_change`, z. B. Abkühlen nach dem Härten). Der Boden des Substratblocks gleitet in
  der Vorgabe (`support`), damit ein Substrat sich bei gleichmäßiger Erwärmung wie ein Halbraum frei
  ausdehnt; eingespannt wahlweise. Ausgänge: `height` (u_z der von oben sichtbaren Fläche),
  `residual` (Oberseite des Bauteils ohne Hub, daneben NaN), `motion` (Hub = mittlere Verschiebung
  der Oberseite längs der Achse, Gauß–Legendre je Zellkante; Restverformung RMS und Spitze; Kippung
  null aus Symmetrie; Hub über der Substratoberseite am Rand des Gebiets), `temperature`,
  `profile`, `height_phase`, `report`. Referenzfälle: BP1 dünne Klebschicht mit Schrumpf s unter
  einem steifen Bauteil, Hub −s t (1 + ν)/(1 − ν) – Fehler −0,31 t/a bei a/t = 25, 50, 100
  (Toleranz t/a, Konvergenz erster Ordnung); BP2 gleichmäßiges ΔT bei einem α, Boden gleitend:
  freie Ausdehnung, exakt (2e-13, Toleranz 1e-9); BP3 Bauteil so breit wie das Gebiet = der
  Schichtstapel (≤ 7e-6, Toleranz 1e-3). Ohne Kehle, Konvektion, Kontakt am Schichtrand und
  Kippung (B2, 3D).

## [0.9.0] - 2026-12-01

### Neu

- **Block `analysis.camera_noise`** (#174): das Kamerasignal mit Rauschen aus einem Bild der
  Bestrahlungsstärke, damit ein Workflow eine Nachweisgrenze liefert und nicht nur den
  systematischen Fehler. Lineares Kameramodell nach EMVA Standard 1288 (Release 4.0 Linear):
  Photonen μ_p = A E t λ/(h c) je Pixel (A aus dem Raster des Bildes oder `pixel_mm`, λ als
  Parameter – das Bild trägt keine Wellenlänge), Elektronen η μ_p plus Dunkelsignal, Schrot- und
  Dunkelstromrauschen Poisson-verteilt, Abschneiden an der Sättigungskapazität, Ausleserauschen
  normalverteilt, wahlweise Digitalwerte (Offset, e⁻ je DN, Bittiefe, Rundung, ADC-Bereich) und
  Mittelung über `frames` Bilder. Abgeschnittene Pixel stehen im `note`. Eingang `irradiance`,
  Ausgänge `image` (e⁻ oder DN), `sigma` (Standardabweichung je Pixel aus dem Modell) und `report`
  (mittleres Signal, SNR, Sättigungsanteil, absolute Empfindlichkeitsschwelle μ_p.min bei SNR = 1
  und die Bestrahlungsstärke dazu). `noise` = `sample` zieht eine Realisierung aus `seed` und
  einem Hash des Eingangsbilds (jede Stellung eines Sweeps zieht unabhängig und reproduzierbar),
  `expectation` gibt den Erwartungswert ohne Zufall. `imaging.Image` hat dafür das Feld `unit`
  (leer: W/mm²), `display.image` zeigt es an, `meta.replicates` behält es im Mittel. Tests CN1–CN9:
  Mittelwert und Varianz gegen das Modell (Toleranz fünf Standardfehler), Photonentransferkurve
  mit Steigung 1, Mittelung, Sättigung, Dunkelbild, Determinismus, Erwartungswert,
  Nachweisgrenze (Gl. 26), Kette Quelle → Detektor → Rauschen → Anzeige.

- **Eingang `height` am Spiegel** (#173): Eine Höhenkarte – die Verformung aus
  `hpfem.thermoelastic` oder eine gemessene Topografie – liegt auf der Fläche eines `rtt.mirror`
  (zusätzlicher `grid_sag`-Term; eine vorhandene Form bleibt). Damit rechnet die Kette Heizung →
  Verformung → Interferogramm in einem Workflow. Lage in den lokalen Flächenkoordinaten
  (`height_offset`), Höhen zum Licht (Sag = −h, `docs/konventionen.md`); das Raster deckt die ganze
  Öffnung (dahinter 0 oder der Randwert, `height_outside`; Strahlen jenseits eines Rasters gingen
  verloren), höchstens 1025 Knoten je Achse; Karten mit Lücken (NaN) werden abgelehnt. Die
  Höhenkarte geht in den Schlüssel der Caches ein und wird je Sweep einmal ausgewertet. Tests: eine
  gleichmäßige Höhe h = der um h zum Licht verschobene Spiegel (Michelson, auf 1e-6); eine
  Sinus-Höhe verschiebt die Phase des Interferogramms (vier Phasenschritte) um 2 k h (auf 5 %);
  ohne Verbindung unverändert.

- **Durchsichtige Schichten in `hpfem.thermoelastic`** (#175, Stufe L1): je Schicht des `stack`
  die Brechzahl `refractive_index` und `thermo_optic` (dn/dT, 1/K); durchsichtig sind die
  obersten Schichten mit Brechzahl, das Substrat bleibt undurchsichtig. Neue Ausgänge:
  `interfaces` – u_z jeder Grenzfläche (Oberseite jeder Schicht, zuletzt die des Substrats) als
  Liste von `HeightMap`, die erste ist `height` – und `optical_path` – die Änderung des einfachen
  optischen Wegs durch die durchsichtigen Schichten, Δ(OPL) = ∫ [(dn/dT) ΔT + n ε_zz] dz, als
  `HeightMap` (mm, > 0 länger; n ε_zz integriert zu n mal der Dickenänderung, ΔT mit Gauß-Legendre
  längs der Zellkanten). Bei Modulation Amplituden, die Phasen in `interfaces_phase` und
  `optical_path_phase`; `profile` und der Bericht zeigen Δ(OPL). Vorzeichen in
  `docs/konventionen.md`. Referenzfälle: R-L1 Harzfilm 5 µm auf Silizium unter einem breiten Fleck
  bei 1 kHz gegen die 1D-Schichtlösung bei einachsiger Dehnung – Dickenänderung 1,5e-4 (Toleranz
  3,8e-3: thermischer FE-Fehler und Querdehnung des Substrats), thermooptischer Anteil 7e-5 (2e-3),
  Δ(OPL) 1,2e-4, Phasen ≤ 0,03° (0,3°); R-L2 schrumpfender durchsichtiger Film: Δ(OPL) = n Δt auf
  2e-5 (5e-4).
- **Schrumpf in `hpfem.thermoelastic`** (#178, Stufe S1): je Schicht des `stack` der lineare freie
  Schrumpf `shrinkage` (s, dimensionslos, Vorgabe 0; s > 0 schrumpft), an hp-FEM als isotrope
  Eigendehnung −s I (achsensymmetrisch mit Umfangsanteil); er addiert sich im Löser zur thermischen
  Dehnung. Der neue Eingang `shrinkage` (ein `imaging.Image` von s auf der Probe) gibt der obersten
  Schicht ein Profil s(r) an Stelle ihres Parameters (Ringmittel um die Achse des Modells). Schrumpf
  ist statisch: nur mit stationärer Heizung; ohne Heizung (`spot_power` 0) rechnet der Block den
  Schrumpf allein. Referenzfall R-S1: Harzfilm 10 µm mit s = 1 % auf einem steiferen Substrat,
  einachsig gedehnt, Oberfläche um s t (1 + ν)/(1 − ν) abgesenkt – auf Silizium 4,5e-3 (Toleranz
  0,5 E_f/E_s = 1,2e-2, Zug des freien Filmrands), auf einem 1000-mal steiferen Substrat 2,0e-4
  (Toleranz 5e-4); Schrumpf 0 ändert nichts, Schrumpf und Heizung überlagern sich linear.
- **Lunker in `hpfem.thermoelastic`** (Konzept #165, Rest von TM2): `defects` – ein zylindrischer
  Hohlraum auf der Achse (Tiefe seiner Oberkante, Höhe, Radius); seine Zellen fehlen im Netz,
  seine Wände sind adiabatisch und spannungsfrei. Referenzfälle: ein breiter Lunker unter einer
  Schicht der Dicke d ist unter einem breiten modulierten Fleck die Platte mit isolierter Rückseite,
  θ = q coth(σd)/(κσ) (auf 1e-4 bzw. 5e-4, Phase 0,1°); ein Lunker 5 μ tief ändert die Temperatur
  an der Oberfläche nicht (4e-5). Beispiel: ein Lunker (Radius 50 µm, 20 µm hoch) 20 µm unter einem
  10-mW-Gauß-Fleck hebt die Mitte stationär von 0,118 auf 0,135 nm, bei 1 kHz die Amplitude von
  0,046 auf 0,061 nm.
- **`hpfem.thermoelastic` mit modulierter Heizung** (Konzept #165, Stufe TM2; hp-FEM #168): mit
  `frequency` > 0 ist die Bestrahlungsstärke die Amplitude einer modulierten Heizung; hp-FEM löst
  die zeitharmonische Wärmeleitung (komplexe Amplitude), die quasistatische Elastizität nimmt sie
  als komplexe Temperatur. `height` und `temperature` sind dann Amplituden, die neuen Ausgänge
  `height_phase` und `temperature_phase` die Phasenverzögerungen (°), `profile` zeigt beide, der
  Bericht die Diffusionslänge μ = √(2κ/(ρc ω)) je Schicht – die Tiefe, aus der das Signal kommt.
  Die Schichten brauchen dafür `heat_capacity` (ρc; Silizium als Vorgabe 1,63·10⁶ J/(m³ K)); das
  Netz löst μ in jeder Schicht auf, das Gebiet reicht 10 μ über den Fleck hinaus. Referenzfälle:
  R-T3 thermische Welle unter einem breiten Fleck (Amplitude qμ/(κ√2), 45°; auf 1e-3), R-T4 Film
  auf Substrat gegen die 1D-Schichtlösung (Amplitude 2e-3, Phase 0,2°). Braucht hp-FEM 0.8.

## [0.8.0] - 2026-12-01

### Neu

- **Strenge Proben bewegen**: Ein Block, der eine Raytatouille-Fläche ersetzt (`fg.grating`,
  `hpfem.grating` als Probe), hat wie ein Spiegel den Eingang `drive` (Verschiebung längs der
  Normalen, z. B. ein z-Scan über `meta.sweep`), und sein `pose`-Eingang (R26) bewegt ihn starr.
  Bewegt wird die ersetzte Fläche im System: Die strenge Lösung (Jones-Tabelle, Feldoperator) hängt
  nicht davon ab, wo das periodische Gitter steht – sie kommt aus dem Cache, der Weg des Lichts zur
  verschobenen Ebene bringt die Phase k·dz·(cos θ_m + cos θ_ein) jeder Ordnung. Ein z-Scan über eine
  strenge Probe kostet so viel wie über einen Spiegel. Ein Block, den ein Aktuator trägt
  (`keep_pose`), bewegt sich weiter nur mit dem Aktuator. Tests: das bewegte Spiegelgitter ist der
  bewegte Spiegel (Strahlen und Felder), ein Phasengitter außerhalb des Fokus ist das Gitter im
  Fokus mit der Phase der Bewegung in seiner Tabelle (Talbot), ein Sweep fährt die Gitterprobe.
- **Block `hpfem.thermoelastic`** (Konzept #165, Stufe TM1; Linnik-Mikro-Dilatometer): die
  thermoelastische Verformung einer laserbeheizten Probe mit hp-FEM – stationär, achsensymmetrisch,
  Schichtstapel (`stack`, das letzte Element das Substrat). Eingang `heating`: die
  Bestrahlungsstärke des Heizlasers auf der Probe (Image eines Detektors des Heizpfads; ohne ihn ein
  Gauß-Fleck aus `spot_power`, `spot_radius`), absorbiert als Wärmestrom in die Probe
  (`absorptance`). Ausgänge: `height` (Verschiebung der Oberfläche zum Licht als Höhenkarte auf dem
  Raster des Heizbilds), `temperature` (K), `profile` (u_z und ΔT über r), `report`. Adapter
  `adapters/hpfem_thermoelastic.py` (alle Umrechnungen mm ↔ m, W/mm² ↔ W/m²); braucht hp-FEM mit
  Randwärmestrom und achsensymmetrischer Wärmeleitung (hp-FEM #257, Vorschläge #166, #167).
  Referenzfälle: R-T1 Kreisscheibe auf dem Halbraum (Mitte q_s a/κ, auf 0,5 %), R-T2 Steigung von
  u_z über ln r = −α (1 + ν) P/(2π κ) (auf 1 %), Film aus Substratmaterial ändert nichts, Gauß-Fleck
  als Bild = als Parameter. Modulierte Heizung, Lunker und 3D folgen mit TM2/TM3.

### Behoben

- **Interferometer mit ersetzter Probe interferiert wieder** (#170): Ein Pfad durch einen
  Fremdblock (`fg.grating`, `hpfem.grating` als Probe) führt das Licht der unpolarisierten Quelle
  als zwei Eingangspolarisationen (Schlüssel 0 und 1), ein reiner Raytatouille-Pfad führte Strahlen
  als eine skalare Gruppe (Schlüssel 0, fest x̂) – und den Rahmen der beiden Polarisationen legte
  die Achse fest, die am wenigsten parallel zum Strahl ist, die zwischen Feldpunkten springt. Bei
  außeraxialer Quelle (EHT mit schiefer Köhler-Beleuchtung) trug das Licht beider Arme am
  Polarisator verschiedene Schlüssel: kein Interferenzterm, keine Streifen. Jetzt ein Rahmen für
  alle Pfade und Feldpunkte (x̂ quer zum Strahl, ŷ nur bei einem Strahl fast längs x), und reine
  Pfade laufen mit zwei Polarisationen und Polarisations-Raytracing, sobald ein Pfad einen
  Fremdblock enthält (sonst unverändert). Referenzfall: Michelson, Testspiegel durch eine Tabelle
  J = −I ersetzt, gibt das Bild des Spiegels für Feldpunkte auf der Achse, längs x, längs y und
  schräg (auf 1e-9; vorher 15 % bzw. 50 % daneben); mit J = −diag(a, b) interferiert jede
  Polarisation mit ihrem Partner.

## [0.7.1] - 2026-12-01

### Behoben

- **Ein- und Ausgang gleichen Namens** (Raytatouille Fusion #216): `find_cycle` führt Ein- und
  Ausgänge als eigene Knoten – ein Block mit Eingang und Ausgang `topography` (`confocal.scan`) bzw.
  `budget` (`kli.sensitivity`) war eine Rückkopplung auf sich selbst, und jeder Workflow mit ihm
  scheiterte an `graph.cycle`. Statt dessen meldet `validate` den Fehler des Plugins als
  `graph.socket_duplicate` (ein Socket-Name ist je Block eindeutig). Dateien mit den alten Namen
  laden mit den neuen (`io.INPUT_RENAMES`: `confocal.scan` `topography` → `sample`,
  `kli.sensitivity` `budget` → `previous`; die gespeicherten Sockets und die Links hinein).
- **Modell nur aus Datenblöcken** braucht keinen Ast: `graph.no_branch` nur noch, wenn das Modell
  Licht führende Blöcke hat – die Aufbauten der Mess-Plugins (Konfokal, EHT) auf einem leeren
  Workflow liefen sonst nicht.

## [0.7.0] - 2026-12-01

### Neu

- **Meta-Block um einen Meta-Block**: Das Maß eines eingesammelten Sweep-Ergebnisses ist der
  Mittelwert seiner Maße – damit sammelt ein `meta.sweep` die Ergebnisse eines anderen, z. B. eine
  Toleranz um einen z-Scan (Sensitivitäten der KL-Interferometrie, KLI-U). Testfall W108.
- **Konzept Plugin für KL-Interferometrie** (Entwurf mit ersten Entscheidungen): Weißlicht-Interferometer
  zur Topografiemessung als eigenes Plugin – Blöcke für die Auswertung der Korrelogramme, Aktionen
  für Aufbau, Spektrum, Topografie und Scanplanung, Lücken im Unterbau, Stufen KLI-0 bis KLI-5
  und Referenzfälle (`docs/konzept-plugin-kl-interferometrie.md`).
- **Höhenkarten** (Konzept KL-Interferometrie, Lücke V2): Datentyp `height_map` mit
  `graph.heightmap.HeightMap` (Höhen in mm, NaN ohne Wert, Güte, Hinweis; Mittelwert, RMS,
  Spitze-Tal) und der Anzeige-Block `display.height_map` (Höhen in nm, Pixel ohne Höhe leer).
  `display.image` übernimmt Achsen und Einheit einer Ansicht, die sie angibt; `display.plot`
  zeigt eine Ansicht mit Kurven (z. B. ein Korrelogramm) unverändert. Testfälle W105–W107.

## [0.6.1] - 2026-11-30

### Behoben

- **Gewichte der Wellenlängen und Feldpunkte** eines Raytatouille-Systems
  (`wavelengths[].weight`, `fields.points[].weight`) wirken jetzt auf die Leistung der
  Kohärenzgruppen von `rtt.source` – Faktor w_λ·w_Feld auf die Leistung, für R und H, ganze Pfade
  und knotenweise; eine Gruppe mit Gewicht 0 wird nicht gerechnet. Ohne Gewichte rechnet ein
  System bitgleich wie bisher. Damit lässt sich ein Spektrum (Weißlicht, LED) oder eine gewichtete
  ausgedehnte Quelle direkt im System angeben (#155). Testfälle W102–W104.

## [0.6.0] - 2026-11-29

### Neu

- **Doppelbrechende Partikel** (Raytatouille Fusion ADR 0011, Stufe M4b):
  `material.birefringent_particle` (drei Mie-Kugeln, im Rayleigh-Grenzfall exakt) und
  `adapters.hpfem_particle` (hp-FEM, über Orientierungen gemittelt; Server-Job mit `write_job` /
  `particle_from_runs`). CI: hp-FEM 0.6.1. Testfälle MT24–MT26.
- **Raue Lackoberfläche** (Raytatouille Fusion ADR 0011, Stufe M4b): `coating.coating(…,
  roughness=α)` – GGX-Mikrofacetten an der Oberfläche, verlustfrei (`ggx_interface`,
  `interface_flux`); seidenmatte und matte Lacke. Testfälle MT22–MT23.
- **Untergründe des Lacks** (Raytatouille Fusion ADR 0011, Stufe M4b): `coating.coating` nimmt als
  Untergrund eine Albedo, eine glatte Fläche mit n,k (`fresnel_into`: Fresnel aus dem Bindemittel,
  z. B. Metall unter Klarlack) oder eine undurchsichtige `Bsdf`; was zwischen Deckfläche und
  spiegelndem Untergrund nicht gestreut wird, bleibt kohärent. Testfälle MT19–MT21.
- **Lacke aus Partikeln** (Raytatouille Fusion ADR 0011, Stufe M4a): `material.ParticleScatter`
  (Querschnitte und Phasenfunktion, orientierungsgemittelt, unpolarisiert; Datentyp `particles`),
  `material.mie_particle` (Mie-Reihe), `adapters.cliffordbem.particle_scatter` (CliffordBem über
  Lebedev-Orientierungen und beide Polarisationen gemittelt, `particle_mesh`), `coating.coating`
  (Adding–Doubling: Bindemittel mit Partikeln, glatte Deckfläche, Lambert-Untergrund → `Bsdf`).
  Testfälle MT14–MT18.
- **SpeckleBem-Läufe für raue Flächen** (Raytatouille Fusion ADR 0011, Stufe M3b,
  `adapters.specklebem_rough`): `RoughJob` und `write_job` schreiben die Fälle einer BSDF (λ, θᵢ,
  Realisierungen, s und p) als `job.json` mit einem Laufskript über SpeckleBems Python-API für einen
  Server (ε in SpeckleBems Konvention, ein Operator je Fläche, Wiederaufnahme, `STOP`);
  `bsdf_from_runs` liest die zurückkopierten Ordner als `material.Bsdf` (kohärenter Anteil
  erwartungstreu über die Realisierungen, inkohärenter als BRDF, s/p gemittelt, der Rest absorbiert).
  Testfälle MT11–MT13.
- **Raue Flächen, Näherung** (Raytatouille Fusion ADR 0011, Stufe M3a): `material.RefractiveIndex`
  (n + ik über λ, Fresnel), `material.Topography` (Gauß- oder Exponential-Statistik oder eine
  Höhenkarte; PSD, aus der Karte als Periodogramm mit Hann-Fenster, ringgemittelt),
  `material.rayleigh_rice` (BSDF: Rayleigh–Rice-BRDF mit den vier Polarisationsfaktoren,
  kohärenter Anteil mit Debye–Waller, Transmission in ein Dielektrikum oder Absorption);
  Datentypen `nk` und `topography`. Testfälle MT7–MT10.
- **BSDFs im Workflow** (Raytatouille Fusion ADR 0011, Stufe M2): Datentyp `bsdf` für Sockets
  (`graph.model.DATA_TYPES`); `material.resample` rastert eine BSDF auf andere Gitter um (linear in
  λ und θᵢ, Klassen energieerhaltend über ihre Überdeckung in (sin²θ, Δφ)), `material.mix` mischt
  zwei BSDFs (die zweite auf das Gitter der ersten). Testfälle MT4–MT6.
- **Materialdaten für den Path Tracer** (`rtt_fusion.material`, Raytatouille Fusion ADR 0011,
  Stufe M1): `Spectrum` (Werte über λ in µm) und `Bsdf` – isotrop und unpolarisiert, kohärenter
  Anteil R/T, BRDF/BTDF als Mittelwerte über Klassen in (θₒ, Δφ), Absorption, Energiebilanz mit
  `check` –, Dateien `.bsdf` (`save`/`load`, Zip der Port-Daten) und analytische Erzeuger
  `lambert` und `ggx_conductor` (wie das Material „metal“ des Path Tracers). Testfälle MT1–MT3.
- **Strahlwege durch den ganzen Workflow zum Zeichnen** (`graph.ray_paths`): `ray_paths(graph,
  registry, evaluators, shared)` rechnet die Detektoren knotenweise nur mit Strahlen (jede
  Verbindung auf R, keine Felder am Fokus) und schreibt dabei jede Raytatouille-Verfolgung mit
  (`_trace_run(..., owner=)`, die Startpunkte der Quelle). Blöcke anderer Art – ein
  FourierGrating-Gitter oder -Stapel, ein hp-FEM-Gitter – verschieben die Strahlen ohne
  Raytatouille; ihre Ausgänge werden als Eckpunkt mitgeschrieben, und die Stücke werden je Strahl
  verbunden (gleicher Kohärenzschlüssel und Pupillenpunkt `source_xy`, das Stück des Blocks, mit
  dem der Pfad des Bündels weitergeht). `min_power` lässt Bündel weg, die schwächer sind als
  dieser Anteil des stärksten durch denselben Block (schwache Beugungsordnungen). Für CAD: *Trace
  rays*, wo ein Zweig durch Gitterblöcke führt – bisher endeten die Strahlen dort vor dem ersten
  Gitter (ein „(aim)“-Stück des Raytatouille-Systems).
- **Aktuatoren (`fusion.actuator`)**: ein Wert für einen Tisch des Aufbaus – Verschiebetisch unter
  einem Belichtungskopf, Drehhalter, Fokusantrieb. Der Wert setzt einen freien Parameter des
  Raytatouille-Systems (`parameter`, innerhalb `min`/`max` seiner Zeile) und verschiebt die Blöcke,
  die der Tisch trägt (`moves`: „Block.Komponente“ oder „Block.Komponente*Faktor“, dx dy dz in mm,
  rx ry rz in rad oder mit `unit` „deg“ in Grad), um Faktor·(Wert − `zero`) als ihren Lage-Offset
  `pose_by_<Aktuator>`. Ein getragener Block, der ein Raytatouille-Element ersetzt hat, behält
  seine eigene Lage (`keep_pose`), sodass die Bewegung nur einmal zählt. Damit rechnen der Prozess
  der Engine und ein Anbieter hinter dem JSON-Kanal gleich. Der Executor wendet die Aktuatoren vor
  jedem Lauf an. Ein Meta-Block treibt einen Aktuator über dessen Eingang `drive` und setzt ihn
  danach zurück. Unbekannte Parameter oder Blöcke, ein Ausdrucksparameter oder ein Wert außerhalb
  des Bereichs sind `exec.param`. REFERENCE.md 2.12.

### Geändert

- Die eigene Fassung von `fit_curvature` (#141) wird nur noch für Fieldtracing 0.2.0 eingesetzt.
  Fieldtracing 0.2.1 behebt die Endlosschleife selbst (PhotonPower/Fieldtracing#86) und bringt
  außerdem den richtigen Debye-Träger für Pupillen neben der Achse (#85) und mit konkavem Umriss.

### Behoben

- **Felder aus gefalteten Strahlbündeln** (#135, Fall 2, Leistung): Hinter einer aberrierten
  Linse kreuzen die Randstrahlen die übrigen, und die Abbildung der Pupille auf die Portebene
  faltet sich. Ein Feld aus allen Stichproben zählt die Überlappung nur einmal: Hinter dem
  FrObSy-Objektiv ging so die Hälfte der Leistung verloren. `field.rays_to_fields` macht ein
  Feld je Schicht (zusammenhängende Bereiche eines Vorzeichens der Jacobi-Determinante) auf
  derselben Ebene mit demselben Kohärenzschlüssel; ausgebreitet und addiert tragen sie das Licht
  beider. Die Umwandlungen R → H auf Verbindungen, in `fusion.convert` und am Detektor nutzen
  sie; eine ungefaltete Abbildung gibt wie bisher ein Feld. FrObSy-Belichtungskopf, Kamera bei
  feinen Streifen: 0,031 W statt 0,008 W (Kontrast 0,96); verschobener Kopf: Kontrast 0,993 statt
  0,986, gedreht 0,999 statt 0,962. Stichproben an den Faltlinien bleiben draußen (dort trägt die
  geometrische Amplitude nicht); bei starker Faltung bleibt das Ergebnis eine Näherung.
- **Kamera bei verschobenem Kopf endete nicht** (#135, Fall 1): Die Krümmungsanpassung von
  Fieldtracing 0.2.x (`fit_curvature`) löst ein lineares Programm auf einer wachsenden Teilmenge
  der Abtastpunkte. HiGHS löst auf etwa 1e-7 genau, die Schleife verlangt 1e-9. Liegen alle
  verletzten Punkte schon in der Teilmenge, wächst sie nicht mehr, und dasselbe Programm wird ohne
  Ende gelöst. RTT-Fusion setzt für Fieldtracing 0.2.x eine Fassung ein, die dann mit dem größten
  Residuum als Schranke endet. Die Kamera des FrObSy-Belichtungskopfs bei DX = 0,25 mm rechnet
  damit in 5 s: Periode 33,8 µm, Kontrast 0,986 (Referenz 34,02 µm, 0,988).
- **Felder: kein Raster über 2 GiB** (#135): Eine Ausbreitung, deren Raster mehr als
  `field.FIELD_GRID_BYTES` brauchen würde (19944² Debye-Punkte forderten 17,8 GiB), wird mit
  `exec.field` abgelehnt, bevor das Raster angelegt wird. Die Meldung nennt Abtastwerte, Speicher
  und was hilft.
- **Leeres Kamerabild bei großem Gitterabstand** (#135, Fall 2): Bei Gitterabstand 10,5 mm
  bildet das FrObSy-Objektiv die steilen Randstrahlen stark aberriert ab. Ein paar Strahlen
  (0,8 % der Leistung) landen bis 8 mm neben der Kamera und bestimmten Ausdehnung, Achse und
  Raster des Feldes (Pupille 5 mm statt 0,3 mm). Die Ausbreitung legte den Fokus dann neben das
  Fenster. Abtastpunkte, deren Strahlen mehr als zwei Fensterbreiten von der Fenstermitte landen,
  bleiben jetzt aus der Ausbreitung heraus; das Protokoll nennt Anzahl und Leistungsanteil.
  Debye um die eigene Achse des Feldes gilt nur noch, wenn der Fleck gut innerhalb der
  Debye-Periode liegt, sonst wird um den Fokus gerechnet. Kamera: Streifen mit 25,92 µm
  (Referenz 25,92 µm), Kontrast 1,0. Die Leistung im Bild ist in dieser Stellung zu niedrig:
  Hinter dem Objektiv kreuzen sich die aberrierten Strahlen, und ein Feld aus einer Punktwolke
  zählt die überlappenden Bereiche nur einmal (0,014 statt 0,030 W je Bündel).
- **„auto“ an der Kamera blieb bei Strahlen** (#135, Fall 3): Der knotenweise Detektor
  beurteilte nur das erste ankommende Bündel, das Felder ergab. Bei verschobenem Kopf fokussierte
  dieses Bündel Millimeter neben dem Fenster. Jetzt werden alle Bündel einer Wellenlänge
  beurteilt. Licht, das neben dem Fenster landet, entscheidet nicht, und ein Bündel, das sich
  nicht beurteilen lässt, wird übersprungen.

## [0.5.2] - 2026-11-25

Die Kamera hinter der Tubuslinse im FrObSy-Belichtungskopf blieb in Raytatouille Fusion leer: ein
Detektor im Plugin-Prozess kannte den Plan seiner Verbindung nicht (#137).

### Behoben

- **Felder in einen Detektor im Plugin-Prozess** (#137): Raytatouille Fusion rechnet die `rtt.*`-
  Blöcke im Raytracer-Plugin, hinter dem JSON-Kanal eines `BlockProvider`. Der Plan der
  Verbindungen lag nur in der Engine, und so hielt der Detektor dort eine Verbindung auf H für R. Er
  ließ die Felder, die auf der Verbindung entstanden, unbeachtet und gab ein leeres Bild ohne
  Meldung (Kamera hinter der Tubuslinse im FrObSy-Belichtungskopf). Jede Anfrage nennt jetzt die
  geplante Darstellung der Verbindungen am Block (`"plan"`), und der Anbieter gibt sie dem Block als
  `Context.plan`. Ein Block vor einer H-Verbindung setzt damit auch dort den Brechungsindex hinter
  sich (#131). Kommen am Detektor Felder an, ohne dass ein Plan H sagt, rechnet er trotzdem mit
  ihnen und vermerkt das an der Verbindung.

## [0.5.1] - 2026-11-25

Rückmeldungen aus dem Modell der Zweigitter-Interferenzlithografie (#119–#125, #88) und dem
FrObSy-Belichtungskopf (#132, #133): Gitter im Durchlicht als Schritt eines Astes, Bündelindex und
tote Bündel an Gittern, dispersive Port-Medien, Startstrahlen einer gedrehten Blende, Feldbilder mit
einem Fokus neben der Achse, der Index hinter der letzten Fläche vor einem ersetzten Block; ein
knotenweiser Detektor auf „auto“ entscheidet am ersten Bündel, das ihn erreicht; `replace_block` auf
Modellen und alte Graphen mit Gittern im Durchlicht als Modell, sodass kein Skript mehr Version 1
schreiben muss.

### Hinzugefügt

- **`replace_block` auf einem Modell (Version 2)**: Verbindungen und Ast-Schritte ziehen auf die
  Ports des neuen Blocks – gleicher Name, sonst der einzige Port, sonst nach den Ästen: wo das Licht
  eintritt `front` (auch der eine Port eines Spiegels), wo es austritt der Port, in den der Typ von
  dort streut (`back`); nicht eindeutig: ValueError. Der neue Block behält die Raytatouille-Daten
  des alten (`rtt`, `runs` nach den neuen Ports). Dieselbe Regel nutzt der Editor von Raytatouille
  Fusion. Damit braucht kein Skript mehr den Socket-Graphen (Version 1).
- **Alte Graphen mit Gittern im Durchlicht als Modell** (#120, Folge): `model_from_graph` liest eine
  Kette `out` → `in` von Gittern auf `side = transmitted` (wie Skripte sie schreiben) über den
  hinteren Port `back_out`, statt mit „a port has one connection“ abzubrechen; die Äste laufen
  front → back. Ein Gitter auf „reflected“, das Licht an einen anderen Block weitergibt, bleibt
  abgelehnt.
- **Gitter im Durchlicht als Schritt eines Astes** (#120): `fg.grating` und `hpfem.grating` haben
  einen zweiten Port `back` mit dem Ausgang `back_out`, der immer die transmittierten Ordnungen
  liefert (Streutabelle front → front und front → back, wie `fg.stack`). Damit liegt ein
  Transmissionsgitter zwischen zwei Nachbarn im Modell (Version 2), etwa zwei Gitter
  hintereinander. `out` bleibt wie bisher (die Ordnungen der Seite `side`); alte Dokumente sind
  unverändert gültig. Eine Tabelle nur reflektierter Ordnungen am Rückport meldet das klar. Beim
  Ersetzen eines Blocks geht ein Socket, für den mehrere passen, an den der gleichen Seite, sonst an
  den vorderen Port.

### Behoben

- **Workflow-Dokument eines frischen Modells**: `workflow.model_document` setzte erst die Sockets
  eines Knotens und leitete daraus dann die Ports ab – Typen mit deklarierten Ports (die Gitter:
  `front`, `back`) bekamen die Namen `in`/`out`, und das Dokument ließ sich nicht wieder lesen
  („no port 'front'“). Betraf Modelle ohne gespeicherte Ports, z. B. aus Skripten oder aus der
  Umwandlung eines alten Graphen; von CAD geschriebene Dokumente tragen die Ports schon.
- **Knotenweiser Detektor auf „auto“ urteilt über Licht, das ihn erreicht**: er entschied zwischen
  Strahlen und Feldern nur am ersten ankommenden Bündel. Verfehlt das den Detektor (eine
  Beugungsordnung neben der Optik), blieb er bei Strahlen, auch wo die anderen Bündel auf ihn
  fokussieren – im FrObSy-Modell zeigte die Kamera hinter Objektiv und Tubuslinse nur einen
  geometrischen Strich statt der Streifen des Substrats (×100, 33,8 µm). Jetzt entscheidet das erste
  Bündel, dessen Licht ankommt.
- **Index hinter der letzten Fläche vor einem ersetzten Block** (#88, Befund 2): im geteilten Pfad
  (ein Fremdblock wie `fg.grating` an der Stelle der Probe) trugen die Strahlen den Index des
  Mediums, durch das sie an der letzten Fläche ankamen – hinter einem Objektiv dessen letztes Glas
  (1,886) statt Luft. Jeder folgende Weg (`Plane.intersect`, der Block, Teil B) zählte (n − 1)·t
  zu viel; bei einem geneigten Feldpunkt ist das ein Phasenkeil, und das Feld (H) fokussierte
  neben seinen Strahlen: an der Pupillenkamera des 100×-Modells verschmolzen die Paare der
  Beugungsordnungen zu je einem Fleck dazwischen, mit Kopien außerhalb der NA. Jetzt gilt das
  Medium hinter der Fläche (`medium_front`/`medium_back`); die Flecken liegen wie im Strahlmodell
  (0,199 · 0,316 · 0,590 · 0,707 · 1,098 · 1,215 · 1,488 mm), mit 8 und 16 Ringen gleich.
- **Feldbilder mit einem Fokus neben der Achse des Felds** (#88, Befund 1 und die Fälle A und B):
  Rayleigh–Sommerfeld und Debye legen ihr Ergebnis um die Achse der Feldkoordinaten, die im
  Schwerpunkt des Bündels liegt. Ein Bündel, das daneben fokussiert (außeraxialer Feldpunkt, eine
  von mehreren Beugungsordnungen, ein steiles Teilbündel), landete auf einer periodischen Kopie,
  am Rand oder gar nicht im Bild. `field.propagate_to` rechnet den Fleck jetzt dort, wo die
  Strahlen landen: Rayleigh–Sommerfeld um diesen Punkt, Debye um die eigene Achse mit einem
  Fenster, das Detektorfenster und Fleck enthält, bei einem Fleck weiter als einen halben
  Pupillenradius daneben um den Fokus. Zwei kohärente ±1-Ordnungen im Fokus einer Linse geben den
  Fleck in der Mitte mit Streifen der Periode λf/(2·Versatz) und Kontrast 1; ein Teilbündel unter
  37° ist nicht mehr leer. Felder, die ganz mehr als eine Fensterbreite neben dem Fenster landen,
  werden mit einer Protokollzeile übersprungen (bisher z. T. riesige Debye-Gitter). Offen: Debye
  um den Fokus mit einer Pupille neben der Achse liefert in Fieldtracing einige Prozent zu viel
  Spitze (Entwurf `docs/issue-entwurf-fieldtracing-debye-pupille.md`).
- **Gitter: Index der gebeugten Bündel** (#121): `fg.grating` und `hpfem.grating` setzen den Index
  einer Ordnung auf das Medium, in dem sie läuft (transmittiert: Substrat, reflektiert:
  Einfallsmedium), wie `fg.stack`. Bisher behielt das Bündel den Index des Einfallsmediums; der
  nächste Block rechnete den optischen Weg mit n = 1, ein `fg.stack` dahinter meldete den falschen
  Index. Kommen Strahlen in einem anderen Index an, als die Tabelle erwartet, nennt das Protokoll es.
- **Gitter und Stapel mit einem Bündel ohne lebende Strahlen** (#122), z. B. die gesperrte
  Polarisationsgruppe hinter einem idealen Polarisator: `fg.grating`, `hpfem.grating` und
  `fg.stack` überspringen es (bisher Absturz in der Tabelle bzw. eine unnötige Lösung).
- **Dispersives Superstrat oder Substrat im FourierGrating-Adapter** (#123): `{"n": {"sellmeier":
  …}}` (und die anderen Modelle von FourierGrating M22) am Port wertet FourierGrating bei der
  Wellenlänge aus (`material_eps`, FourierGrating 0.20); ein älteres FourierGrating meldet es klar
  statt eines `TypeError`.
- **Startstrahlen bei einer gedrehten ersten Blende** (#125): kann `make_rays` einen Pfad nicht
  zielen (gefaltet, gedreht), laufen die Ersatz-Startstrahlen jetzt längs der Feldrichtung im
  Rahmen der ersten Fläche – ein Laseraustritt längs +x vor einem Umlenkspiegel wird getroffen.
  Erreicht kein Startstrahl das Ende eines Pfades, nennt das Protokoll es (bisher ein Bild der
  Leistung 0 ohne Hinweis).
- **Zwei ersetzte Raytatouille-Blöcke ohne `rtt`-Daten** (#124): ihre Plätze heißen nach ihrem Ort
  (`(removed /root/children/1)`); bisher zweimal `(removed)`, und das System kompilierte nicht.
- **Feldausbreitung mit der Methode „mixed“** (#119): wählt Fieldtracings Planer eine Methode ohne
  Operatorkette (`mixed`: F_min ≤ 1 und F_max ≥ 1/ε, z. B. viele Ringe in einen Fokus), nimmt
  `propagate_to` die der nächsten Auswahlregel (nahe einer Kaustik Debye oder Rayleigh–Sommerfeld,
  sonst SFT oder FFT) und nennt das im Protokoll, statt mit einem `ValueError` abzubrechen;
  `near_focus` folgt derselben Wahl.

## [0.5.0] - 2026-11-24

hp-FEM als zweiter rigoroser Gitterlöser im Workflow (R35): Block `hpfem.grating`, Jones-Tabellen
aus jedem Adapter mit Port-Wellen.

### Hinzugefügt

- **hp-FEM-Gitter im Workflow** (Stufe R35): Block `hpfem.grating` – das rigorose Gitter von
  `fg.grating` mit hp-FEM statt FourierGrating, Sockets eines Spiegels, Beugungsordnungen als
  Kanäle. Das Gitter ist ein hp-FEM-Job (Schema v1, Aufgabe „grating“: Zelle, Netz,
  Materialien, Stapel, Löser), als Datei (`job`) oder im Block (`job_data`, „Check workflow“
  bettet ihn ein; eine Netzdatei bleibt außerhalb und wird gemeldet). Der Block baut um die
  Strahlen einer Wellenlänge eine Jones-Tabelle aus dem hp-FEM-Adapter (eine Richtung: genau
  dort; sonst Knoten alle `sigma_step`, höchstens `max_nodes`, je Knoten zwei FEM-Lösungen) und
  hält sie im Operator-Speicher. Felder und Spektren kommen als Strahlen an. Neu im Adapter:
  `structure_from_job` (Zelle aus dem Job mit hp-FEMs eigenem Leser, Ports auf Ober- und
  Unterkante von Streuern und Stapel) und `front_index`, `back_index`, `period_um` am Handle.
  Tests W99–W101 (Fresnel, hp-FEM direkt und Energie, Tabelle gegen die direkte Lösung). In
  Raytatouille Fusion bietet das hp-FEM-Plugin den Block an.

### Geändert

- `couplings.jones_table` baut Tabellen aus jedem Adapter mit Port-Wellen (FourierGrating,
  hp-FEM), nicht mehr nur aus FourierGrating; der Strahlengang von `fg.grating` steckt in
  `grating.rays_through` und gilt für beide Gitterblöcke (Ergebnisse unverändert).

## [0.4.0] - 2026-11-20

Biosensoren in der Fusion (RTT-Fusion#106: D13, Piloten K5 und K8): Datenports für BioOptoMD und
BindOptiX, Emitter an der Sensoroberfläche durch einen Schichtstapel, ideale Abbildung, Antwortkarte
für BindOptiX und die Zeitschleife.

### Hinzugefügt

- **Zeitschleife `bindoptix.time_loop`** (D13 Schritt 5, Pilot K8): ein Meta-Block über dem
  optischen Graphen. Die Biologie rechnet BindOptiX und liefert die Belegung B
  (`data.occupancy`); der Block setzt den Zustand des Emitters (`emitter.dipole_layer`,
  `state`) auf jeden Zustand von B, wertet den beobachteten Ausgang (Kamerabild) je Zustand
  einmal aus (gecacht, Optik einmal je Design) und setzt die Bilder über der Zeit exakt als
  Σ_s f_s(t)·I_s zusammen (Emitter sind inkohärent). Zustände ohne Fluorophor nennt
  `dark_states`. Ergebnis `TimeSeries` (`image(t, spot)`, `measures` über der Zeit, Kurven in
  `display.plot`). Tests W98: Bild bei f = (½, ½) = halbes inkohärentes Bild aller Emitter
  (1e−9), Optik genau einmal je Zustand, dunkle und fehlende Zustände, Kette mit B aus
  BindOptiX. Ein Szenario-Format, mit dem der Block die Biologie selbst starten kann, ist in
  BindOptiX vorgeschlagen (PhotonPower/BindOptiX#44).
- **Antwortkarte M aus dem Schichtstapel** (Pilot K5, Stufe K5d): Block `emitter.response_map`
  (Stapel wie `emitter.dipole_layer`, Adschicht aus N, Höhen `heights_nm`, Detektorbereiche
  `regions` als NA-Bänder im Substrat oder in der Lösung) gibt BindOptiX' `EmitterResponseTable`
  aus – A_tot, A_rad und A_det je Höhe als diag(a∥, a∥, a⊥) aus einem x- und einem z-Dipol
  (`adapters.bindoptix.response_tensors`, `response_table`). Damit läuft die Kette K5 → K8 ohne
  hp-FEM: `emitter.response_map` → `bindoptix.signal`. `couplings.dipole_layers.band_power`: die
  Leistung in einem NA-Band einer Seite. Überlappende Bereiche einer Seite sind ein Fehler.
  Tests W97: Tensoren = quadratische Form gekippter Dipole (1e−9, auch mit Gold), Spiegel =
  Spiegeldipol (DP4), BindOptiX nimmt die Tabelle an (DP6), Quantenausbeute und Sammelanteil
  = direkte Raten (DP5), Signal der Kette = ausgeschriebenes Modell, Diagnosen.
- **Block `optics.ideal_imaging`** (Pilot K5, Stufe K5c): ein ideales aplanatisches Mikroskop
  (Objektiv mit NA im Medium des Spektrums, Tubuslinse, Vergrößerung M, Bild umgekehrt) für
  Winkelspektren S nach Richards–Wolf: Spektrum auf die Objektebene, je Welle n′ sin θ′ = n sin θ/M,
  Feld in der Meridionalebene gedreht, Amplitude leistungserhaltend, Phase erhalten; Ausgang am
  Bildpunkt mit Punktquellen-Abtastung, so dass der Detektor die Summe der Wellen direkt bildet.
  Wellen jenseits der NA fallen weg (Anteil im Protokoll). Kette Emitter → Mikroskop → Detektor
  mit S. Tests W96: Leistung in der NA erhalten (1e−9), Bild eines Dipols bei NA 0,1 = Airy
  (1,8e−4), Verschiebung um −M·Δ (1e−9), z-Dipol als Ring mit Minimum auf der Achse.
- **Block `emitter.dipole_layer`** (Pilot K5, Stufe K5b): Fluorophore an der Sensoroberfläche als
  Lichtquelle. Eingänge Q (Dipol-Reihe, Zustand `state`, Stichprobe `samples`/`seed`) und N
  (Adschicht über der Oberfläche) sind optional; ohne Q ein Dipol aus `dipole` und `height_nm`.
  Der Stapel (Substrat, `layers` unter der Oberfläche wie ein Goldfilm, Adschicht, Lösung) wird je
  Emitter mit `couplings.dipole_layers` gelöst, Nahfeld und überkritisches Licht eingeschlossen.
  Jeder Emitter gibt ein kontinuierliches Spektrum S mit eigener Kohärenzgruppe, mit der
  Abtastung einer Punktquelle am Fußpunkt, verschoben auf die Port-Ebene (`distance`), so dass
  S → H → R dahinter gehen. Gesammelt wird im Substrat oder in der Lösung (`collect`); das
  Sensorsystem wird nach der Spiegelregel von `in_rtt_frame` (DP8) in die Pose gelegt. Leistung:
  `power_w` (freier Dipol) mal Anteil in der NA. `couplings.dipole_layers.angular_spectrum_grid`
  löst den Stapel einmal je θ für drei Einheitsdipole. Tests W95: Leistung = Anteil aus
  `rates` (2e−4, auch mit Gold), Wellen = gespiegeltes Winkelspektrum (1e−9), Emitter inkohärent
  und seitlich verschoben um e^(−ik∥·Δ), Profil gleich dem Lösungsmittel ändert nichts.
- **Dipol in einem planaren Schichtstapel** (Pilot K5, Stufe K5a, `couplings.dipole_layers`): je
  transversaler Wellenzahl der Stapel mit dem Dipol als Primärfeld (Weyl) gelöst, TE/TM über
  stetige Tangentialfelder, nur abklingende Exponentialfaktoren. `rates` gibt die Gesamtrate
  (Chance–Prock–Silbey), die Leistung nach oben und unten, den Anteil in einer NA und die
  Absorption, normiert auf den freien Dipol; `angular_spectrum` das Winkelspektrum je Raumwinkel
  im Substrat oder oben, überkritisches Licht (SAF, SPCE durch Gold) eingeschlossen. Der Dipol
  darf in einer Schicht sitzen (Adschicht aus n(z)). Tests W94: homogenes Medium = freier Dipol
  (Fernfeld 1e−12), Spiegel = Spiegeldipol (Fehler wie 1/|n|, < 1e−4 bei n = i·10⁵), Nahfeld-Rate
  = abgestrahlte Leistung ohne Verluste (1e−9), Gold absorbiert, Quadratur konvergiert (1e−6),
  Leistung des Winkelspektrums = Fluss ins Glas (1e−6).

- **BindOptiX als Datenknoten** (D13 Schritt 3, RTT-Fusion#106): Block `bindoptix.signal`
  (Eingänge `excitation` F, `response` M, `dipoles` Q, `occupancy` B; Ausgang `rates`) rechnet mit
  dem Signalmodell von BindOptiX (`bindoptix.signal.spot_rates_s`) die mittlere erkannte
  Photonenrate je Rezeptor, Spot, Zeit und Detektorbereich (`adapters.bindoptix.SignalResult`,
  in `display.plot` als Kurven über der Zeit). Q trägt alle Zustände, ein Eingang genügt; Q geht
  unverändert im Sensorsystem hinein (DP8). Detektorbereiche der Antwortkarte werden über den
  Parameter `regions` („label=bereich, …“) gebunden, unbekannte oder doppelte Namen sind
  `exec.data`; eine Karte mit einem Bereich braucht keine Bindung. Eine Feldkarte, die auf I₀
  normiert ist, wird mit `port_irradiance_w_m2_per_mw` und Status L/K/P je mW am Eingang
  umgerechnet. Dazu die Dateiblöcke `data.field_map`, `data.response_map`, `data.occupancy`
  (Umschlag `raytatouille-result`, gelesen von BindOptiX). BindOptiX wird erst bei Bedarf
  importiert (ohne C++-Kern nur NumPy und SciPy); fehlt es, ist das `exec.solver`. Tests W93
  (`tests/test_adapter_bindoptix.py`, ohne BindOptiX übersprungen): Rate gegen das ausgeschriebene
  Signalmodell (1e−12), Mischung nach der Belegung (DP7), Q im Sensorsystem bei einem Feld linear
  in z (DP8), Bindung der Bereiche, Diagnosen, Kurven.
- **Datenblock `biooptomd.layer` rechnet** (D13 Schritt 2, RTT-Fusion#106): liest ein
  Laufverzeichnis von BioOptoMD (Manifest `biooptomd-layer.json`: Profil-CSV mit Δz, n_Lösung und
  λ, je Rezeptorzustand eine `.npy` der Tracker-Reihe (n_replicas, n_frames, 7) in nm) und gibt
  `profile` (N) und `dipoles` (Q) aus. Q (`adapters.biooptomd.DipoleSeries`) bleibt im
  Sensorsystem von BioOptoMD; ins RTT-System rechnet erst ein Lichtknoten um
  (`DipoleSeries.in_rtt_frame`, Spiegelregel DP8). `read_layer`/`write_layer` im Adapter
  (`write_layer` ist die Vorlage für einen Export in BioOptoMD). Die Dateien gehen mit Größe und
  Änderungszeit in den Cache-Schlüssel ein. Neue Diagnose `exec.data` für fehlende oder falsche
  Datendateien. Tests W92: Rundreise bitgleich mit Replikaten und Frames, Spiegelregel
  ausgeschrieben, neu geschriebener Lauf wird neu gelesen, Diagnosen.

## [0.3.3] - 2026-11-19

### Geändert

- **Vektorielles Strahlbild (R32).** `imaging.coherent_image` (die Darstellung R an
  `optics.detector`, `rtt.detector` und `display.beam`) interpoliert je Strahl den komplexen
  Feldvektor a·prt·jones statt |a| mit einer mittleren Phase je Bündel; Felder einer
  Kohärenzgruppe addieren sich als Vektoren, das Bild ist Σ |E|². Licht orthogonaler
  Polarisation interferiert damit nicht mehr (vorher Streifen mit Sichtbarkeit 1), elliptisches
  und zirkulares Licht interferiert mit dem Überlapp seiner Polarisationen – wie in den Feld- (H)
  und Spektrumsbildern (S). Für Licht einer gemeinsamen linearen Polarisation bleibt das Bild
  gleich. `Image.ray_power` nimmt |a·prt·jones|². Tests W91: Zweistrahlinterferenz gegen
  I = cos θ (|e₁|² + |e₂|² + 2 Re(e₁·ē₂ e^(2ikx sin θ))) für parallele, gekreuzte, gleich und
  gegenläufig zirkulare und elliptische Polarisation (1e−9), prt im Bild.
- Die Beispielsysteme mit Raytatouille (Michelson, Linnik, Geisterplatten, K1, Kalkspat) geben
  dieselben Bilder (≤ 9e−16). W52 (Geist eines Singletts knotenweise gegen den ganzen
  Raytatouille-Pfad, der keine Polarisation trägt) weicht um 1,7e−5 ab statt < 1e−9: Die
  Polarisation dreht sich über die Pupille, und zwischen Nachbarstrahlen wird sie linear
  interpoliert (Toleranz 1e−4, `docs/plan-r31-polarisation.md`, Nachtrag R32). W43 (Michelson mit
  gekipptem Spiegel, R) weicht um 1,8e−6 ab: Die Felder der beiden Arme stehen 4 mrad schräg und
  interferieren nicht mehr vollständig (Toleranz 1e−5; mit H wie bisher 1e−9).

## [0.3.2] - 2026-11-19

### Hinzugefügt

- `optics.collimated_source.ellipticity_deg` χ (−45° … 45°, Vorgabe 0): elliptische und
  zirkulare Polarisation als gewöhnlicher Zahlparameter, damit auch in JSON-Dokumenten und im
  Knotendialog von Raytatouille Fusion. `polarisation` ist dann die große Halbachse p̂, das Feld
  cos χ·p̂ + i sin χ·(d × p̂) (tan χ = kleine/große Halbachse; χ > 0: S3 > 0, das Feld dreht von p̂
  nach d × p̂, Zeitkonvention e^(−iωt)). Ein komplexes `polarisation` zusammen mit χ ≠ 0 oder
  |χ| > 45° ist `exec.param`. Tests W90: Stokes-Parameter (1, cos 2χ, 0, sin 2χ) am schrägen
  Strahl, χ = 45° gleich (1, i, 0)/√2, zirkulares Licht durch den Fresnel-Rhombus wird linear.

## [0.3.1] - 2026-11-19

### Korrigiert

- Referenz für Agenten, Abschnitt 0.1: fieldtracing (`photonpower-fieldtracing`), fouriergrating
  und raytatouille gibt es auf PyPI; nur die übrigen Module kommen von GitHub.

### Hinzugefügt

- Befehlsreferenz für Sprachmodelle und Agenten im Paket: `src/rtt_fusion/REFERENCE.md`
  (englisch, kompakt: Orientierung, Denkmodell mit Darstellungen, Planer samt R30f, Umwandlungen,
  Kohärenz, Einheiten, Vorzeichen und Polarisation nach R31; lauffähige Rezepte; Blockkatalog;
  öffentliche API je Modul; Diagnosecodes mit Abhilfe; Stolperfallen und Stellschrauben der
  Laufzeit; Erkundung zur Laufzeit). Zugriff ohne Repository: `python -m rtt_fusion.reference`
  (`--list`, `--section NAME`, `--blocks [TYP …]`, `--blocks --live`) und
  `rtt_fusion.reference(abschnitt)`; `help(rtt_fusion)` nennt beides in der ersten Zeile, das
  README oben (damit auch die Beschreibung auf PyPI).
- Der Blockkatalog darin wird aus der Registry erzeugt (`tools/gen_llm_reference.py`,
  `rtt_fusion._reference.catalogue_markdown`): je Blocktyp Kategorie, benötigte optionale Module,
  nativ gerechnete Darstellungen, Sockets, Ports, Abhängigkeiten und Parameter mit Typ,
  Vorgabe, Einheit und Bereich. `tests/test_llm_reference.py` prüft, dass er aktuell ist, dass
  jeder Blocktyp seine Voraussetzungen nennt, dass jedes mit `python run` markierte Beispiel
  läuft (mit `needs=…` ohne das Modul übersprungen, mit `RTT_FUSION_REQUIRE_MODULES=1` Fehler), dass
  die Datei Paketdaten ist und die Kommandozeile sie ausgibt. Der Wheels-Workflow prüft sie im
  installierten Wheel.

### Geändert

- Planer, Stufe R30f (Entscheidung des Maintainers, `docs/plan-s-spektren.md`): „auto“ wählt S
  ohne Kostenvergleich auf Verbindungen zwischen zwei Blöcken, die S nativ nehmen, wenn das Licht
  am Quellblock ein Spektrum ist – hinter einer Verbindung mit S, hinter `fusion.convert` mit
  `to = S` und durch eine Kette nativer Blöcke (Gitter, Stapel, verdichtete Gruppe, Teilchen)
  dahinter. Der Plan sagt damit S, wo ein Spektrum fließt (bisher R mit der Anzeige „R→S“), und
  plant keine Umwandlung S → R → S. Strahlen werden nicht von selbst zu Spektren; bei gemischten
  Eingängen, vor Blöcken ohne S und wo die Gültigkeit S ablehnt, gilt die Kostenrangfolge wie
  bisher. Ergebnisse ändern sich nicht; Pläne mit Strahlen (Linnik, Beispiele, K3) bleiben gleich.
- Neu: `Requirements.produces` (was ein Block abgibt, was auch immer ankommt), aus dem Attribut
  `produces` der Auswerter (`fusion.convert`: sein `to`), `Executor.produces`,
  `workflow.produces_of`; `workflow.checked` gibt es dem Planer mit.
- Tests mit der beabsichtigten Planänderung angepasst: `fusion.convert(S)` → Detektor,
  Gitter → Stapel → Detektor hinter einem Spektrum und K3 mit S in das Teilchen planen S.
- Komplexe Polarisation der Strahlen, Stufe R31 (Plan `docs/plan-r31-polarisation.md`): die
  Polarisation eines Strahls ê = prt·jones ist ein komplexer Einheitsvektor, elliptische
  Polarisation übersteht jede Umwandlung. Wo das Feld eines Strahls in Skalar und Rest geteilt
  wird (`light.split_field`: |a| = |f|, Phase entlang der großen Halbachse), gibt es keine
  Projektion auf eine reelle Richtung mehr: H → R (`field.field_to_rays`, damit S → R und das
  Umtasten auf gekippte Detektoren), Strahlweg von `fusion.particle`, Gitter und Stapel
  (`grating.split_prt`), geteilte Raytatouille-Pfade. `optics.interface` und `fusion.condensed`
  tragen die Fresnel- bzw. Tabellenmatrix in prt (`light.physical_split`), gemischtes s/p-Licht
  und der Phasensprung der Totalreflexion sind exakt; der skalare Faktor bleibt für s- und
  p-Licht der bisherige. Der Debye-Weg des Teilchens nimmt die Phase der Strahlamplitude mit.
  Lineare Polarisation rechnet wie bisher (bis auf Rundung). `RayBundle` nimmt reelle `prt` und
  `jones` (Port-Daten von vor R31) als complex128; neu `RayBundle.field_vectors()`.
  Abnahme W86–W89 (`tests/test_complex_polarisation.py`, `tests/test_particle_spectra.py`): die
  Rückstreuung der Kugel auf einem um 1,5 mrad gekippten Detektor wie ungekippt (bisher bis
  13 % weniger an den Diagonalen), Fresnel-Rhombus gegen die Randbedingungen, Rundreise
  H → R → H eines elliptischen Gauß-Strahls mit gleichen Stokes-Parametern.

## [0.3.0] - 2026-11-19

### Hinzugefügt

- Spektren ebener Wellen (S) auf Verbindungen, Stufe R30a (`graph/spectrum.py`, Plan
  `docs/plan-s-spektren.md`): Lichttyp `SpectrumBundle` (Kohärenzgruppe, Port-Ebene mit
  Phasenbezug im Ursprung, `ports.PlaneWaves` mit Raumwinkeln dΩ, Abtastung für den Rückweg) und die
  Umwandlungen H → S (punktweise Fourier-Transformation von Fieldtracing, wo die lokale
  Fresnel-Zahl groß ist, sonst FFT auf einem Gitter), G → S (Gitterfeld über
  `ports.to_plane_waves`), S → H (inverse PFT bzw. FFT zurück auf die Stützstellen), R → S und
  S → R (über H). Die Ausführung wandelt an den Ports (`Executor._convert`): eine Verbindung mit S
  trägt Spektren, ein Block, der S nicht nimmt, bekommt ein Feld (S → H) oder Strahlen (S → R).
  Diagnosen als Warnung im Protokoll: `exec.spectrum_cut` (Anteil der Leistung, der evaneszent
  wegfällt), `exec.spectrum_rays` (Bündel nicht groß gegen λ). Abnahme W76–W78
  (`tests/test_spectrum_links.py`): Gauß-Strahl gegen das analytische Winkelspektrum, Rundreisen,
  Leistung, Fokus gegen Richards–Wolf.
- `execute.WITH_SPECTRA` = {R, H, S}; `workflow.available()` gibt es mit fieldtracing zurück.
- Planer: `Requirements.native` (was jeder Block nativ nimmt); „auto“ wählt S nur zwischen zwei
  Blöcken, die beide S nativ nehmen (Entscheidung 3). Bisherige Pläne bleiben unverändert.
  `workflow.native_of` und `workflow.checked(..., evaluators)` liefern es für das Dokument.
- `fusion.convert` rechnet `to = S` (G und P melden weiter `exec.convert_unsupported`).
- Detektor und freie Ausbreitung mit S, Stufe R30b: `optics.detector` und `rtt.detector` (ganze
  Pfade und knotenweise) nehmen Spektren nativ und bilden das Bild aus der Summe der ebenen Wellen
  auf den Pixeln (`spectrum.spectrum_image`) – exakt für diskrete Wellen (Streifen zweier ebener
  Wellen), für kontinuierliche Spektren die Quadratur des Winkelspektrums ohne Fresnel- oder
  Debye-Näherung, solange die Wellen für das Fenster dicht genug liegen (Prüfung des
  Phasenschritts; sonst S → H und Ausbreitung wie bei H, mit Vermerk im Protokoll).
  Gitterspektren auf parallelen Ebenen als zwei Matrixprodukte (`spectrum.grid_sum`). Felder
  und Spektren auf einem Eingang interferieren. Freie Ausbreitung im Spektrum
  `spectrum.propagate` (Plan S4): Phase e^(ik·Δr) je Welle, gekippte Ebenen mit Drehung in den
  neuen Rahmen, evaneszente und nicht vorwärts laufende Wellen fallen mit `exec.spectrum_cut`
  weg; die PFT-Abtastung wandert mit, sodass S → H auf der neuen Ebene gilt. Abnahme W79–W80
  (`tests/test_spectrum_detector.py`).
- Gitter, Schichtstapel und verdichtete Gruppen mit S, Stufe R30c: `fg.grating`, `fg.stack` und
  `fusion.condensed` nehmen Spektren nativ und geben Spektren ab. Jede Welle geht für sich durch
  FourierGrating (derselbe Weg wie der Feldoperator, `apply_many`; wahlweise mit verifizierter
  Interpolation auf dem Gitter eines Gitterspektrums) bzw. durch die Ebene-Wellen-Tabelle der
  Gruppe; Ordnung n liegt bei k∥ + n·K, jede Ordnung ein eigenes Spektrum, kontinuierliche
  Spektren bleiben kontinuierlich (Δ²k unverändert), diskrete bleiben diskret (Entscheidung 1).
  Die Abtastung geht mit (`spectrum.order_support`), sodass S → H hinter dem Block gilt; ein
  Gitterspektrum behält sie auch bei der Ausbreitung zwischen parallelen Ebenen. Mit H am Eingang
  rechnen die Blöcke wie bisher. Diagnose `exec.spectrum_rays` bei S → R für Ordnungen, deren
  Spektren sich überlappen. Abnahme W81–W83 (`tests/test_spectrum_blocks.py`): zwei Gitter als
  Kette gegen FourierGrating mit beiden Gittern in einer Struktur und gegen die H-Kette,
  Σ Ordnungen = R + T, Stapel und verdichtete Platte gegen die Airy-Formel je Welle.
- `SpectrumBundle` als Port-Daten (`portdata`, Blöcke anderer Prozesse): die Abtastung eines
  Gitterspektrums (`GridSupport`) ist jetzt reine Daten (Gitter, Bins, Stützstellen) statt einer
  Funktion.
- Streukörper mit S, Stufe R30d: `fusion.particle` nimmt Spektren nativ (Auswerter R und S) und
  gibt das rückgestreute Fernfeld als Spektrum ab. Das Einfallsspektrum geht ohne inneres R → S
  an CliffordBem: im Spektrum auf dessen Port verschoben (`particle.incident_waves`, exakte Phase
  je Welle, Achse = Normale des Spektrums). Das Fernfeld wird ein kontinuierliches Spektrum im
  gespiegelten Rahmen mit der Abtastung einer Punktquelle im Teilchen, 100 Wellenlängen davor
  (`particle.scattered_spectrum`), sodass S → H dort die Kugelwelle E∞ e^(ikr)/r ist und S → R
  Strahlen vom Teilchen weg liefert. Strahlen am Eingang rechnen wie bisher (Debye je Strahl,
  Strahlen vom Mittelpunkt). Abnahme W84–W85 (`tests/test_particle_spectra.py`): W29–W31 mit
  S-Verbindung, Fernfeld eines Dipols, K3 ohne Strahlen zwischen Fokus und Teilchen gegen
  CliffordBem allein.
- Diagnose `exec.spectrum_support` (`spectrum.SupportError`): S → H oder S → R eines
  kontinuierlichen Spektrums ohne Abtastung (hinter einer verdichteten Gruppe) meldet den Block
  und den Ausweg, statt als „diskrete Wellen“ zu scheitern (offener Punkt aus R30c).
- `spectrum.subset` (Teilmenge der Wellen mit ihrer Abtastung) und `spectrum.towards`.
- Genutzte Darstellung je Verbindung, Stufe R30e: `Executor._convert` trägt in `Context.used` ein,
  was eine Lichtverbindung im Lauf getragen hat (`representation`, z. B. S auf einer mit R
  geplanten Verbindung, wenn ein Spektrum aus `fusion.convert` einen Detektor erreicht), die
  Umwandlungen vom Ausgang der Quelle bis zu dem, womit der Verbraucher rechnet (`chain`, z. B.
  „H→S“ oder „S→H→R“), und einen Satz (`reason`) – überall, wo nicht nur Strahlen über eine
  R-Verbindung gehen, und auf jeder S-Verbindung. `workflow.with_used` gibt die Kette als
  `links[key]["used_chain"]` und je Verbindung eines Modells als `connections_used_reason` weiter;
  die CAD-GUI zeigt R→S an der Verbindung und die Kette im Tooltip.

### Geändert

- Standard von `fusion.convert` ist `to = H` statt S (Plan S6).
- Die Licht-Sockets der Blöcke `optics.*` nehmen R, H und S (vorher R und H); die Ausführung wandelt
  S an ihren Ports.
- `rtt.detector` mit S auf der Eingangsverbindung rechnet im Modus ganzer Pfade nicht mehr still mit
  Strahlen, sondern wandelt die Felder hinter der letzten Fläche in Spektren (offener Punkt aus
  R30a). Die Licht-Sockets importierter Raytatouille-Systeme (`importer`, `topology.unroll`,
  `parts`) nehmen R, H und S; vor den übrigen Raytatouille-Blöcken wandelt die Ausführung S in
  Strahlen. Pläne mit „auto“ bleiben unverändert.
- `field.field_image` aufgeteilt in `field_sums` (Feld je Kohärenzgruppe auf den Pixeln) und
  `image_of`; `field.pixel_centres`.
- Licht-Sockets von `fg.grating`, `fg.stack` und verdichteten Gruppen nehmen R, H und S (vorher R
  und H); ihre Auswerter nehmen S nativ (`fusion.condensed`: R und S, Felder als Strahlen). „auto“
  lässt S zwischen ihnen zu, die Kostenrangfolge behält aber R, wo R zulässig ist: bestehende
  Pläne (Linnik mit Gitterprobe, `auflicht_si_gitter`) bleiben unverändert.
- Ein Spektrum auf einer gegen die Blockebene gekippten Ebene mit Abtastung wird vor Gitter und
  Stapel über H auf die Blockebene gebracht (S → H → S), damit die Abtastung erhalten bleibt;
  parallele Ebenen und diskrete Wellen exakt im Spektrum.
- `couplings.grating_field`: die interpolierte Übertragung als `interpolated_transfer` (auch für
  Spektren), `transfer_waves` und `spectrum_through` für Wellen ohne Gitter.
- Licht-Sockets von `fusion.particle` nehmen R, H und S (vorher R und H). Bestehende Pläne mit
  „auto“ bleiben unverändert (R, keine Umwandlungen); nur die Begründung nennt S als zulässig
  zwischen Teilchen und nativen Blöcken („among RHS“).
- Detektor mit S: bevor ein PFT-Spektrum für das Bild über H geht (die Summe der Wellen würde
  falten), fallen Wellen weg, deren Strahlen mehr als `spectrum.REACH` = 10 halbe Diagonalen des
  Fensters an dessen Mitte vorbeigehen (mit Vermerk und Leistungsanteil). Sie erreichen das
  Fenster nicht; ohne das ließen die fast streifenden Richtungen eines Fernfelds den Planer von
  Fieldtracing Wellenausbreitung über die ganze Ebene wählen (Speicher).
- `field._onto` (Detektor gekippt gegen die Feldebene): Stützstellen, deren Strahlen die Ebene
  nicht vorwärts kreuzen, fallen mit Vermerk weg, statt das Bild mit „rays do not all cross the
  port plane forward“ abzubrechen.

## [0.2.1] - 2026-11-18

### Hinzugefügt

- Konvertierungsblock `fusion.convert` rechnet: R → H (Strahlen zu einem Feld auf der Portebene) und
  H → R (`graph/conversion.py`, mit fieldtracing). Licht in der Zieldarstellung geht unverändert
  durch; G, S und P melden `exec.convert_unsupported` mit dem Hinweis auf eine spätere Stufe.
- `exec.no_evaluator` erklärt, dass die Installation den Block nicht rechnen kann (geplanter Typ
  oder Plugin nicht geladen).

## [0.2.0] - 2026-11-18

### Hinzugefügt

- Gitterblock in C++: Die Schleife über die Strahlen (Tabellenbereich, Rayleigh-Anomalie,
  Interpolation der Jones-Tabelle, PRT-Matrix) läuft in der C++-Beugungstabelle aus Stufe R12, als
  optionale Erweiterung `rtt_fusion._diffraction` (pybind11, `setup.py`). Ohne Compiler wird das
  Paket ohne sie installiert, und der Block nimmt weiter die Python-Schleife. Die Ergebnisse sind
  gleich, auch welche Strahlen verworfen werden (`tests/test_diffraction_cpp.py`). Die Wheels sind
  jetzt plattformabhängig (cibuildwheel für Linux, Windows und macOS).
- Glaskataloge im Dokument: `embedded.embed_catalogs` speichert die AGF-Dateien, die der
  Raytracer in die Quelle schreibt (`rtt_catalogs`), als `rtt_catalog_data` im Workflow (Teil von
  `embed_files`). `embedded.load_catalogs` baut daraus und aus den übrigen Dateien die
  Materialbibliothek. Ein Katalog, der sich nicht lesen lässt und nicht im Dokument steht, ist eine
  Warnung (`graph.file_unreadable`) mit dem Hinweis, wie man ihn nachträgt, statt eines Abbruchs.
- Wheels und PyPI: `.github/workflows/wheels.yml` baut das Wheel (reines Python) und die sdist und
  testet das installierte Wheel unter Linux, Windows und macOS. Ein Tag `v<Version>` hängt sie an
  ein GitHub-Release; *Run workflow* auf dem Tag mit `pypi` lädt sie auf PyPI (Trusted
  Publishing, Projekt `rtt-fusion`, Umgebung `pypi`).

- Was ein Block zur Laufzeit auf einem Link „auto“ benutzt hat, steht jetzt in `Context.used`
  (Link-Schlüssel → Darstellung und Grund), z. B. „H“, wenn ein Detektor nahe einem Fokus mit
  Feldern rechnet, sonst „R“. Entfernte Blöcke schicken es mit ihrer Antwort zurück.
  `workflow.with_used(plan, used, graph, model, reg)` trägt es in den Plan ein (`links[k]["used"]`,
  `["used_reason"]`, `connections_used`), damit die GUI am Link „R→H“ zeigen kann.
- Automatische Wellenoptik nahe einem Fokus (`shared["auto_fields"]`, im CAD das Workflow-Panel):
  Ein Detektor, dessen Link auf „auto“ steht, prüft vorab mit einem Feldpunkt und einer
  Wellenlänge je Pfad, ob die Strahlen sich nahe der Detektorebene kreuzen oder fokussieren. Dafür
  nutzt er die Kaustik-Regel des Fieldtracing-Planers (1/F_target > ε). Trifft das zu, rechnet er
  ab der letzten Fläche mit Feldern, als stünde der Link auf H, und schreibt Grund und Kennzahlen
  ins Log. Sonst bleibt er bei Strahlen. Ein Link auf R oder H behält seine Einstellung. Das gilt
  für ganze Pfade, Split-Pfade (Gitter als Probe) und knotenweise Ausführung.
- Feldpropagation: Die Fehlergrenze ε des Planers von Fieldtracing ist jetzt eine Einstellung des
  Laufs (`shared["field_tolerance"]`, im CAD das Workflow-Panel). Ohne Angabe gilt weiter der
  Standard 0,02. Nahe einem Fokus lässt ε = 0,05 Debye statt Rayleigh–Sommerfeld zu.
- `fg.grating`: Die Auflösung der Jones-Tabelle für den Strahlenweg ist jetzt ein Parameter des
  Blocks (Gruppe „Ray path“): `sigma_step` (Knotenabstand in den Richtungskosinus σ = n·sin θ der
  einfallenden Strahlen, bisher fest 0,01) und `sigma_margin` (wie weit die Tabelle über die
  σ-Spanne hinausreicht; war schon lesbar, aber nicht deklariert).

### Behoben

- Ein System, das Raytatouille nicht übersetzen kann, bricht den Lauf nicht mehr mit einem
  `CompileError`-Traceback ab. Es meldet `exec.compile` mit dem, was fehlt. Fehlen Gläser, weil ein
  Glaskatalog nicht geladen ist, nennt die Meldung den Katalog, die betroffenen Gläser und wo man
  ihn nachträgt.
- Feldpropagation mit Rayleigh–Sommerfeld rechnet in Fieldtracing auf 64² Punkte im Abstand
  λ/(8 sin θ) um die Achse. Ein größeres Bildfenster wurde deshalb stillschweigend auf diesen
  Bereich beschnitten (Pupillenkamera: 218 µm von 11 mm). Deckt das RS-Gitter das Fenster nicht
  ab, nimmt `propagate_to` jetzt Debye, das das Fenster berücksichtigt, und schreibt den geschätzten
  Fehler neben ε ins Log.
- Abtasten eines Feldes auf die Pixel (`field._sample`): Der kubische Spline wird nur noch über
  den Teil des Gitters gelegt, den die Pixel brauchen (`RectBivariateSpline` statt
  `RegularGridInterpolator`). Bei einem Fokusgitter von 2016² dauerte das vorher 26–38 s pro Feld,
  jetzt unter 1 s. Die Genauigkeit liegt in derselben Größenordnung. Beim Auflichtmikroskop
  mit Si-Gitter rechnet die Pupillenkamera (Link H, ε = 0,05) damit in gut 3 Minuten statt gar nicht.
- Entfernte Blöcke (CAD ADR 0010): Ein Detektor mit einem Block eines anderen Plugins auf seinem
  Pfad (R19b, z. B. `fg.grating` als Probe) brach im Prozess des Raytracer-Plugins mit „no
  evaluator for fg.grating“ ab, weil dieser Prozess das Gitter nicht kennt. `register_remote`
  nimmt jetzt die eigenen Evaluatoren der Engine (`local=`); ein Block, dessen Evaluator mit
  `calls(ctx, node)` Blöcke eines anderen Anbieters nennt (`backend_rtt.foreign_blocks` für den
  Detektor), wird damit in der Engine gerechnet, die beide Plugins erreicht.
- `fg.grating` mit Konfiguration, Strahlenweg: Ein Bündel mit nur einer Einfallsrichtung (eine
  ebene Welle, z. B. ein Feldpunkt einer Köhler-Beleuchtung) bekommt seine Jones-Matrizen jetzt
  direkt an seinem σ (`jones_table.point_table`, 4 Lösungen) statt aus einer 4×4×4-Tabelle (128).
  Liegt eine Rayleigh-Anomalie näher als der Tabellenrand, wurde vorher das ganze Bündel verworfen
  („rays outside the table or near a Rayleigh anomaly“). Beim Auflichtmikroskop mit Si-Gitter
  (Λ = 1 µm, λ = 546 nm, σ = 0,447 neben der Anomalie bei 0,454) war das Kamerabild fast dunkel
  und brauchte 6 Minuten; jetzt 3 Sekunden.
- Gebaute Jones-Tabellen liegen im Operator-Speicher statt in `shared`. Im Prozess eines
  Plugins (entfernte Blöcke) ging der Cache nach jeder Anfrage verloren; Bild- und Pupillenast
  bauten dieselbe Tabelle zweimal.
- Die Meldung über verworfene Strahlen nennt die Abhilfe (σ-Rand und σ-Schritt im Dialog).

- `system_from_model` (die Zeichnung des Raytracers nach jeder Bearbeitung im Node-Editor) brach
  mit „branch …: no events for Probe front>front|“ ab, wenn ein Fremdblock (z. B. ein Gitter statt
  des Probenspiegels) für seine Ports keine Ereignisse hält. Ein solcher Schritt beendet jetzt den
  Pfad des Astes wie in `system_from_graph`; bei Raytatouille-Blöcken bleibt es ein Fehler.

- „Check workflow“ warnte bei jedem Block, der einen Raytatouille-Block ersetzt hat (z. B. ein
  `fg.grating` als Probe statt des Spiegels), mit `graph.param_unknown` vor `rtt` und `runs`.
  Diese Daten übernimmt `replace_block` absichtlich; das erzeugte System hält das Element weiter.
  Sie gelten jetzt bei jedem Block als bekannt, andere unbekannte Parameter werden weiter gemeldet.

- Ein Workflow-Dokument rechnet ohne weitere Dateien (W75): `fg.grating` und `fg.stack` nannten
  ihre FourierGrating-Konfiguration bzw. Jones-Tabelle nur über einen Pfad; auf einem anderen
  Rechner (oder ohne Zugriff auf den Ordner) brachen alle Anzeigen hinter dem Block mit „cannot
  read …“ ab. Die Blöcke halten den Inhalt jetzt selbst (`config`, `table_data`;
  `rtt_fusion.graph.embedded`) und lesen eine Datei nur noch, wenn sie keine Kopie haben.
  `workflow.embed_files` übernimmt lesbare Dateien einmalig in die Blöcke (auch in Gruppen) und
  leert die Pfade; unlesbare meldet es als `graph.file_unreadable`, STEP-Dateien von CAD-Schichten
  bleiben außen (`graph.file_external`). Fehlt beides, nennt der Fehler den Weg zur Abhilfe.

- Außeraxiale Bildleistung im Feldpfad lag bis zu 4,7 % über dem physikalischen Maximum, wenn
  eine Blende die Pupille beschneidet (Rest aus #69): Der Debye-Schritt von Fieldtracing füllte
  jede Pupille zur vollen Kreisscheibe auf. Behoben in Fieldtracing #79/#80; der Pin steht jetzt
  auf `ea6da7b`.
- Leistung eines Felds hängt nicht mehr von der Ringzahl ab, wenn eine Blende die abgetastete
  Pupille beschneidet (Nebenbefund in #69): Ein Feld reicht nur bis zu seinen äußersten
  Stützstellen, mit dem Ringraster allein also bis zu einem Ringabstand vor der wahren Kante. Für
  Felder (H) bekommen die Startstrahlen jetzt Punkte an der Kante (Bisektion zwischen benachbarten
  Strahlen, von denen einer durchkommt und einer verloren geht, `PointListPupil`). Beispiel: eine
  Blende, die 0,7² der Pupille freigibt, gab vorher 4/9 (Raster), jetzt 0,490 bei 6 und 12 Ringen.

- Meta-Blöcke wirken auf Blöcke anderer Prozesse (#70): Ein `meta.sweep`, `meta.replicates` oder
  `meta.optimise`, der einen Parameter eines `rtt.*`-Blocks ändert (Antrieb, Pose, Parameter),
  blieb wirkungslos, wenn die Blöcke ein anderer Prozess rechnet (in Raytatouille Fusion der
  Normalfall: der Raytracer-Plugin-Prozess) – der Lieferant rechnete mit dem einmal vorbereiteten
  Graphen. Jede Auswertung nennt jetzt die Blöcke, deren Parameter vom vorbereiteten Graphen
  abweichen; der Lieferant setzt seine Kopie vor dem Auswerten auf vorbereitete Parameter plus
  diese Änderungen. Abnahme W74.

- Felder (H) außeraxialer Feldpunkte fokussieren richtig (#69): Raytatouille startet die Strahlen
  eines Feldpunkts im Unendlichen mit OPL 0 auf ihrer Startebene, die nur auf der Achse ihre
  Wellenfront ist. Der Raytatouille-Backend gibt den parallelen Startstrahlen jetzt die Phase der
  ebenen Welle mit, n·d̂·(p − p_ref) mit dem Index des Objektraums; vorher widersprach ψ = k₀·OPL
  den Strahlrichtungen um etwa 90 rad über die Pupille, und Kamerabilder im Feldpfad lagen bis zu
  0,2 mm daneben mit 5- bis 25-fach zu niedriger Spitze. Die Quelle im knotenweisen Lauf trägt
  zudem den Brechungsindex des Objektraums.

### Geändert

- Die Löser-Module mit festen Commits stehen jetzt in `requirements-modules.txt` statt im Extra
  `modules` (PyPI nimmt keine Git-Verweise in den Metadaten an): `pip install -r
  requirements-modules.txt` statt `pip install -e ".[modules]"`. Die Lizenzangabe ist jetzt ein
  SPDX-Ausdruck (setuptools ≥ 77).

- Felder werden bikubisch mit FITPACK (`spectral.bicubic`) auf ihre Stützstellen zurückgelegt;
  `RegularGridInterpolator(method="cubic")` konvergiert auf solchen Gittern nicht.

- Eine Verbindung mit Transport R liefert Strahlen, auch wenn der Block davor ein Feld ausgibt
  (vorher kam das Feld bei einem Empfänger, der Felder nimmt, als Feld an).

- Der Gitterblock heißt jetzt `fg.grating` (vorher `fusion.grating`; CAD ADR 0010, Entscheidung 3:
  Typkennungen tragen das Präfix ihres Plugins). In Raytatouille Fusion liefert ihn das
  FourierGrating-Plugin (W4). Ältere Dateien laden weiter: `io.TYPE_ALIASES` bildet alte
  Kennungen beim Laden auf die neuen ab, gespeichert wird die neue. Abnahme W72.

### Hinzugefügt

- Linnik im Feldpfad (ADR Gitter/Stapel, Stufe F3, Abnahme GF5): Strahlen werden vor einer
  Gitterprobe zum Feld und danach wieder zu Strahlen, im knotenweisen Lauf; `FieldBundle` trägt
  dafür den Ast der Strahlen (`branch`). Der Feldoperator rechnet die Übertragung je Richtung
  einmal und hält sie für den Lauf (die zweite Polarisation kostet nichts); der interpolierte
  Übertrag gibt bei einem Knick im Spektrum (Rayleigh-/Wood-Anomalie) früh auf.

- `fg.grating` nimmt Felder (ADR Gitter/Stapel, Stufe F2): mit einer FourierGrating-Konfiguration
  rechnet der Block jede ebene Welle des Feldes und gibt jede Ordnung der gewählten Seite als
  eigenes Feld aus (Kanal `[m]` wie bei Strahlen); mit nur einer Jones-Tabelle wird ein Feld wie
  bisher an seinem Port zu Strahlen. Der Typ nennt jetzt auch `fouriergrating`, `side`, `n_in` und
  die Feldparameter. Abnahme GF3, GF4, GF6.

- Gitter als Feldoperator, ohne Graph (ADR Gitter/Stapel, Stufe F1): `couplings.grating_field`
  bringt ein Feld in die Ebene eines periodischen Elements, zerlegt es in ebene Wellen, rechnet
  jede mit FourierGrating und gibt je Seite und Ordnung ein eigenes Feld mit dem Träger k_c + nK
  zurück (Nachtrag 1 zum ADR). `fg.stack` nutzt denselben Weg. Neue Wahl `field_transfer =
  "interpolated"`: Übertrag von einem geprüften Teilgitter des Spektrums, für breite Strahlen
  etwa zehnmal schneller. Abnahme GF1, GF2.

- `fg.stack` nimmt Felder (H, Stufe F4b): das Feld wird in die Ebene des Stapels gebracht
  (geometrisch, bei einem Fokus auf dem Stapel durch Wellenausbreitung), ohne seinen Träger auf
  ein Gitter gelegt, in ebene Wellen zerlegt, jede signifikante Welle exakt von FourierGrating
  durchgerechnet und auf die eigenen Stützstellen des Feldes zurückgelegt (ψ bleibt).
  `graph.spectral` hält das für den Feldoperator des Gitters (F1) bereit. Abnahme ST3, GF6.

- Block `fg.stack` (ADR Gitter als Feldoperator und Schichtstapel, Stufe F4a): lateral invarianter
  Stapel homogener Schichten (Beschichtung, Filter, Spiegelschichten) zwischen zwei Medien,
  exakt je Strahlrichtung von FourierGrating gerechnet (N = 0, keine Tabelle); Sockets wie
  `optics.interface`, Licht von beiden Seiten. Die Schichten stehen wie bei FourierGrating vom
  Substrat (hinten) nach oben. Abnahme ST0–ST2 gegen Transfermatrix, Airy-Rekursion und
  `optics.interface`.

- Abnahme W73 (CAD ADR 0010, W4): der Linnik mit einem Phasengitter als Probe, das Gitter bei
  einem Lieferanten hinter einem JSON-Kanal ausgewertet, gibt das Kamerabild des Gitters im
  Prozess der Engine (1e−12).

- Vorbereitete Läufe für fremde Blöcke (CAD ADR 0010, D6, Stufe W3): Blöcke, die mehr als ihre
  Eingänge brauchen – Raytatouille-Blöcke bauen ein System aus den Daten aller `rtt.*`-Blöcke und
  folgen den Ästen des ganzen Graphen –, bekommen vor ihrer ersten Auswertung den abgerollten Graphen
  des Laufs (`prepare`, ein Rückruf des Lieferanten ergänzt z. B. eine Materialbibliothek); die
  Auswertungen rechnen in diesem Kontext. `BlockProvider.handle` nimmt beide Anfragen. Abnahme W71.

- Lieferanten im Workflow-Dokument (CAD ADR 0010, D7): `model_document(…, providers, recorded)`
  vermerkt unter `providers`, welches Plugin (mit Version) einen im Modell benutzten Blocktyp
  liefert, und markiert die Bibliothekseinträge mit ihrem Plugin. Fehlt ein vermerktes Plugin,
  meldet die Prüfung `graph.provider_missing` mit Plugin und Version statt eines unbekannten Typs;
  der Block bleibt mit seinen Daten. Abnahme W70.

- `graph.remote` (CAD ADR 0010, D2/D3, Stufe W2b): Blöcke in einem anderen Prozess. Lieferant:
  `BlockProvider` beschreibt seine Blocktypen (`catalogue`, mit den nativen Darstellungen) und
  rechnet eine Anfrage mit Port-Daten (`evaluate`). Engine: `register_remote` übernimmt die Kataloge
  in die Registry, `RemoteEvaluator` rechnet über eine Anfrage. `NodeType.to_dict`/`from_dict` für
  den statischen Teil (ohne Port-Rahmen). Ein fremder Block bekommt seine Eingänge, Parameter und die
  JSON-fähigen Einstellungen des Laufs. Ein Fehler des Lieferanten oder des Kanals (ein Lieferant,
  der abbricht) ist der `ExecutionError` „exec.remote“ des Blocks; der Lauf geht anderswo weiter.
  Abnahme W69.
- Die Blockbibliothek der Workflow-Engine (`graph.workflow.registry`) enthält auch die allgemeinen
  Optik-Blöcke (`optics.*`: Quellen, Detektoren, Grenzflächen, Teiler, dünne Linse) und den
  Evaluator verdichteter Gruppen (R29), die der Editor schon einstellen kann.

- `rtt_fusion.portdata` (CAD ADR 0010, D4, Stufe W2a): die Werte auf den Links des Workflows als
  Dateien – ein JSON-Baum (Datenklassen, Listen, Zahlen; Gleitkommazahlen bitgenau als Hex, auch NaN
  und ±∞) und je Array eine `.npy`-Datei. Damit rechnet ein Block im Prozess eines anderen Plugins.
  Beim Lesen entstehen nur Klassen aus `rtt_fusion` und `fieldtracing`. Abnahme W68.
- L4, Stufe O3 für FourierGrating: `apply_many` nutzt die S-Matrix in der s/p-Basis der Ordnungen
  (FourierGrating `Simulation.smatrix`, FG #4): ein Eigenproblem je Richtung für beide
  Polarisationen statt zweier Lösungen, gleich `apply`. Mit `bloch=True` ein Eigenproblem je
  Bloch-Familie; dann weicht eine Welle außerhalb der Mitte um den Trunkierungsfehler ab (das
  Ordnungsfenster liegt um die Einfallsordnung, etwa 7e−3 bei N = 6). Ohne `smatrix` (älteres
  FourierGrating) wie bisher. Die CI baut FourierGrating auf dem Stand b3e2c31. Abnahme W67.
- `graph.workflow` (CAD ADR 0010, Stufe W1a): das Workflow-Dokument, das der Node-Editor zeigt –
  Modell mit Sockets und Ports, Blockbibliothek, Diagnosen von Modell und abgerolltem Graphen, Plan
  je Link und je Verbindung – samt Blockzuständen je Block des Modells. Bisher im Raytracer-Plugin
  des CAD; jetzt in der Bibliothek, damit Workflow-Engine und Plugins es gemeinsam nutzen. Die
  bearbeitbaren Felder liefert der Lieferant über einen Rückruf; die Engine übernimmt sie. Abnahme
  W66.

- Bilder warnen, wenn das Licht zu wenige Pixelmitten bedeckt (`Image.note`): Das Feld wird an den
  Pixelmitten abgetastet, ein Fleck kleiner als wenige Pixel fehlt dann ganz oder teilweise, ohne
  dass etwas falsch ist. Die Warnung nennt Pixelgröße, Fleckgröße und ein passendes Fenster. Sie
  prüft geometrisch, nicht über die Leistung, damit Dunkelheit durch Interferenz nicht warnt.
  Abnahme W65.

- Ein Raytatouille-System lässt sich ohne Import im Workflow anlegen (`new_system`): eine Quelle mit
  Standard-Einstellungen (mm/µm, d-Linie, Eintrittspupille 4 mm, ein Feldpunkt auf der Achse),
  bearbeitbar wie die eines importierten Systems, ein leerer Baum, eine Blende und ein Detektor aus
  der Bibliothek und der Ast „main“. Neues Bauteil `rtt.part.stop` (Raytatouille braucht eine
  Blende im Pfad). Abnahme W64.
- L4, Stufe O1 (Plan `docs/plan-l4-operatoren.md`): `apply_many(handle, incidents)` in allen fünf
  Adaptern. CliffordBem nutzt dabei Krylov-Recycling (`use_recycling`, je Wellenlänge), SpeckleBem
  den einmal assemblierten Operator; FourierGrating, hp-FEM und BWPM schleifen, bis die Löser
  Operatoren anbieten (O3). Abnahme W62.
- L4, Stufe O2: Die Aufrufer nutzen `apply_many`. Der Partikel-Block gibt alle Bündel mit demselben
  CliffordBem-Operator in einem Aufruf weiter (Recycling ab zwei Bündeln), die Jones-Tabellen alle
  Punkte einer Wellenlänge (bitgleich, bis FourierGrating einen Operator hat). Abnahme W62b.
- L5: CliffordBem und SpeckleBem nehmen Licht auch am hinteren Port (Richtung −1) an; Ausgänge
  `"back"` (reflektiert), `"front"` (durchgelassen) und `"front_scattered"`. Abnahme W63.

- `section_to_group` (ADR Nachtrag 1): ein Raytatouille-Abschnitt (mehrere Elemente einer Baugruppe
  in einem Block) wird eine Gruppe mit einem Block je Element. Jeder Block hält die Daten seines
  Elements und seinen Teil jedes Durchgangs; die Durchgänge des Abschnitts werden innere Äste, die
  Baugruppe selbst kommt in den Rest des Baums an der Quelle. Das erzeugte System bleibt dasselbe.
  Abgelehnt: ein Abschnitt aus einem Element, ein verschobener Abschnitt, ein Geist durch ihn.
  Abnahme W61.

- S4 (ADR Nachtrag 1): neue Raytatouille-Bauteile aus der Bibliothek (`graph/parts.py`:
  `rtt.part.mirror`, `rtt.part.splitter`, `rtt.part.lens`, `rtt.part.detector`). Das Element ist
  der Parameter `rtt_new` (bearbeitbar wie die Daten importierter Blöcke), die Ports sind fest, die
  Ereignisse eines Durchgangs folgen aus den Ports. Vor dem Abrollen bekommt jedes Bauteil seine
  Stelle im System, eindeutige Flächen-IDs und seine Durchgänge (`prepare_parts`) und rechnet dann
  wie ein importierter Block. Knotenweise Durchgänge werden über die Ports des Ast-Schritts
  gesucht. Ein im Workflow gelöschter Block hinterlässt im erzeugten System eine leere Baugruppe.
  Abnahme W59.

- S2 (ADR Nachtrag 1): Das Raytatouille-Backend rechnet mit dem System, das der Workflow ergibt
  (`importer.system_from_graph`: Baum aus den Daten der Blöcke, Pfade aus den Ästen; kompiliert je
  Zustand). Ohne gehaltene Daten (alte Graphen) weiter mit `shared["system"]`. Knotenweise Durchgänge
  kommen aus den Daten der Blöcke (`runs`), nicht mehr aus Systempfaden; ein eigener Ast aus
  bekannten Durchgängen wird ein Pfad. Ein ersetzter Block behält die Raytatouille-Daten des
  Elements (`replace_block`), das Gitter wirkt an dessen Stelle (R19b). Der Import hält auch die
  Durchgänge von „auto“-Pfaden (ausdrückliche Pfade haben Vorrang, Spiegel reflektieren). Ein Ast
  mit einem Schritt ohne Ereignisse (Geist) gibt einen Zielpfad „<Ast> (aim)“. Abnahme W58.
- S1 (ADR Nachtrag 1, der Workflow ist die Wahrheit): Der Import hält das ganze System im Modell –
  jeder Baumknoten (Element, Baugruppe) mit seiner Stelle im Block, dem alle seine Flächen gehören
  (`rtt`), die Ereignisse jedes Durchgangs im Block (`runs`), die Systemangaben, die übrigen
  Baumknoten und die Reihenfolge der Pfade in der Quelle (`rtt_system`, `rtt_tree`, `rtt_paths`);
  `importer.system_from_model` erzeugt das System daraus zurück. Kanäle umfassen auch
  Ereignisarten, die die Ports nicht unterscheiden (`importer.event_channel`, z. B.
  `P.S1:extraordinary`). Abnahme W57 mit drei Referenzsystemen von Raytatouille. W39 vergleicht
  ohne die neu gehaltenen Daten.
- `Executor.needed(wanted)` und `Executor.status(wanted=…)`: Marken aktuell/veraltet nur für die
  Blöcke, die die gewünschten Ausgänge (die Darstellungen) brauchen, je Block mit den benötigten
  Ausgängen – ein Teiler ist aktuell, auch wenn sein Weg zu einer nicht gezeigten Kamera fehlt
  (W56).
- R29 Verdichten (`graph/condense.py`): `Group.condense` macht eine Gruppe zu einem Block
  `fusion.condensed`, der je innerem Ast eine Tabelle ebener Wellen anwendet (s- und
  p-Koeffizient, Ausfallsrichtung, optischer Weg und Versatz zwischen Ein- und Austrittsebene je
  Einfallsrichtung σ, bilinear zwischen den Stützstellen). Die Tabellen entstehen aus Probewellen
  durch die Blöcke der Gruppe, prüfen seitliche Invarianz und Isotropie (`exec.condense`) und
  liegen im Operator-Speicher im Rahmen der Gruppe. Äste durch die Gruppe nennen weiter ihren
  inneren Ast; der Block wendet genau diese an. Format Version 2 mit `condense`. Abnahme W55.
- R28 Gruppen und Varianten: `Group` und `Variant` im Modell (exportierte Ports und Parameter,
  innere Äste, aktive Variante, `set_variant`), ein Schritt durch eine Gruppe nennt ihren inneren
  Ast als Kanal; `flatten` löst Gruppen auf (verschachtelt, innere Blöcke als `gruppe/block`,
  Prüfungen `graph.group_variant`, `graph.group_ports`, `graph.group_params`,
  `graph.group_branch`); der Gruppenknoten bleibt in der Socket-Form, seine Pose, sein Eingang
  `pose` und seine exportierten Parameter wirken zur Laufzeit auf die Blöcke darin (`_parent`,
  `_bind`, `pose.bind_exported`; der Schlüssel des Ergebnisspeichers enthält die Gruppen).
  Format Version 2 mit Varianten. `optics.thin_lens` (paraxiale dünne Linse für jede Einfallsrichtung).
  Abnahme W53–W54.
- R27 allgemeiner Teiler und Mehrfachumläufe: `optics.interface` (Grenzfläche zweier Medien,
  Fresnel s und p, leistungsnormierte Amplitude, Totalreflexion) und `optics.splitter`
  (verlustfreier Teiler mit vier Ports, Stokes-Beziehungen); `Plane.intersect` rechnet die OPL im
  Medium des Bündels. Umläufe trägt der Modellierer als Äste ein (Abnahme: Airy-Teilsummen).
  Geister in Raytatouille-Abschnitten: Streueintrag `ghost`, Kanal `ghost:<Fläche>,…`, das
  Backend setzt die Ereignisse aus der Flächenfolge zusammen; importierte Abschnitte und Teiler
  haben Ports mit beiden Kanälen, fehlende Sockets ergänzt `unroll`; „auto“-Pfade ohne Ast
  werden für die Runs ausgeschrieben. Testsystem `ghost_plates` (Raytatouille M4), Abnahme
  W50–W52.
- R26 Posen (`graph/pose.py`): Isometrien in Raytatouilles Konvention (Translation, Rotation um
  den Pivot, intrinsisch X → Y → Z); Pose je Knoten ohne Geometrie (Parameter `pose`), Versatz
  `pose_offset` und je Treiber `pose_by_<id>` (sie addieren), Eingang `pose` an jedem Lichtblock,
  Meta-Blöcke treiben eine Komponente (`component`: dx … rz). Die Ausführung übergibt Auswertern
  die geometrischen Parameter in Weltkoordinaten (`posed`); Raytatouille-Blöcke bewegen ihren
  Knoten im Modellbaum starr (`exec.pose` für Teilabschnitte). Port-Lagen (`PortFrame`,
  `NodeType.port_frames` für Quelle, Spiegel, Linse, Detektor, Gitter) und Prüfung der
  Verbindungen (`connection_diagnostics`: `graph.port_facing`, `graph.port_behind`,
  `graph.port_medium`, `graph.port_aperture`, `graph.port_near_field`, `graph.port_tilt`).
  Operator-Speicher `Executor.operators` / `Context.operators`: der CliffordBem-Operator des
  Partikels ohne Lage im Schlüssel. Abnahme W45–W49.
- R25 knotenweise Ausführung im Raytatouille-Backend: `rtt.section`, `rtt.mirror`, `rtt.splitter`
  geben Strahlen je Ast und Besuch weiter (`RayBundle.branch`), die Quelle startet je Ast, der
  Detektor bildet ab bzw. nimmt Felder auf einem H-Band; Runs aus allen Systempfaden; ausgetauschte
  Blöcke (R19b) dazwischen, an der Stelle der ersetzten Fläche; Modus `shared["rtt_execution"]`
  ("nodes", "paths", "auto": knotenweise, sobald ein Ast kein Systempfad ist). Der Import merkt
  sich die Durchgänge der Systempfade (`meta["raytatouille_runs"]`), `graph.branch_backend` prüft
  Äste dagegen statt gegen die Pfadnamen. Abnahme W43–W44: knotenweise = ganze Pfade (≤ 3e−10).
- R24 Ports, Äste im Modell, Format 2 (`graph/topology.py`): Licht-Ports mit zwei Kanälen
  (`PortSpec`, `NodeType.ports`, abgeleitet aus Socket-Namen), Streutabelle (`NodeType.scatter`,
  sonst aus `through`), ungerichtete Verbindungen (`Connection`, Transport je Richtung), Äste nur
  vom Modellierer (`Branch`, `Step`) mit Prüfung `validate_model` (`graph.no_branch`,
  `graph.branch_impossible`, `graph.branch_duplicate`, `graph.port_unknown`, `graph.port_links`,
  `graph.branch_backend`, `graph.observer_ambiguous`); `unroll` erzeugt die Socket-Form als
  minimalen Automaten der Äste (Kopien `id@k` je Besuch, Sammelblock `fusion.sum`), Planer,
  Ausführung und Speicher unverändert; Format Version 2 (`io.model_to_dict`,
  `io.model_from_dict`, Version 1 über `model_from_graph`); `model_from_raytatouille`, der Import
  läuft über das Modell (Pfade als Äste, Beugungsordnungen als Kanäle). Abnahme W39–W42; Ausgabe
  des alten Imports als Referenz in `tests/data/import_v1`.
- ADR-Entwurf „Bidirektionale Ports, Posen, Äste und Gruppen“ (`docs/adr-entwurf-ports-posen-aeste.md`)
  mit der Festlegung P6 des Maintainers (Äste nur vom Modellierer, keine Schleifen im Framework)
  und den Stufen R24–R29; W6 im Konzept als ersetzt markiert.

- R23: Ergebnisse über Läufe – `ResultCache` (Grenze, LRU, Warnung), Schlüssel ohne Rechnen mit
  Umgebung, Treffer sparen alles davor, Meta-Blöcke gespeichert, `Executor.status()`. Tests W37,
  W38.

- R22: Phasenschieber am Spiegel – Meta-Blöcke mit `drive` (aus) und `observe` (ein); Eingang
  `drive` (Datentyp `drive`) an Spiegeln, Abschnitten und Teilern (`NodeType.extra_sockets` für
  importierte Blöcke) sowie am ebenen Spiegel des analytischen Backends: Verschiebung entlang der
  Flächennormalen. Tests W35, W36.

- R21: Darstellungs-Blöcke (`rtt_fusion.graph.display`: `display.image`, `display.plot`,
  `display.beam` als Sonde an jedem Lichtausgang) mit dem Ergebnis `View`; Fortschritt der
  Ausführung (`Context.progress`, `Context.span`, `Context.report`; Raytatouille-Detektor je
  Pfad/Feld/λ, Feldausbreitung, Meta-Blöcke je Wert) und laufender Block (`Context.on_node`).
  Tests W32–W34.

### Geändert

- FourierGrating eingestellt auf 0.18.0 (Commit `174ef93`, statt 0.16.0 `959c93b`): baut auch mit
  Apple clang (FourierGrating PR #2), so dass FourierGrating, Raytatouille und CliffordBem in
  einem Prozess dieselbe C++-Laufzeit teilen; Konventionsdateien unverändert.

### Hinzugefügt

- R19c: Partikel als Probe – Block `fusion.particle` (`rtt_fusion.graph.particle`): fokussierte
  Strahlen als Winkelspektrum (`rays_to_spectrum`), Streuung mit CliffordBem (Adapter R4),
  Rückstreuung als Strahlen (`spectrum_to_rays`); kollimiertes Licht als eine ebene Welle.
  Tests W29–W31. CliffordBem lokal mit Apple clang gebaut (eine Zeile in den Python-Bindings,
  Vorschlag für CliffordBem).

- R20b: `offset` an Raytatouille-Blöcken verschiebt deren Elemente (Kopie des Systems,
  übersetzt je Verschiebung zwischengespeichert); Sweeps und Optimierung wirken damit auf
  importierte Systeme. Test W28.

- R19d: Der Gitter-Block baut seine Jones-Tabelle mit FourierGrating selbst (`fouriergrating`:
  Konfigurationsdatei, `side`: reflektiert/transmittiert), um die einfallenden Strahlen herum
  und zwischengespeichert. Tests W26, W27 (laufen mit FourierGrating, 1D lokal in Sekunden).

- R20: Meta-Blöcke (`rtt_fusion.graph.meta`) – Sweep, Replikate (Mittel der Bilder) und
  Optimierung eines Parameters um den azyklischen Graphen; Parameter als „block.param[i]“,
  gesammelter Ausgang „block.socket“, Messgrößen Spitze/Mitte/Leistung; die Ausführung bietet
  verschachtelte Auswertung (`Context.evaluate`) und ungecachte Evaluatoren. Tests W24, W25.

- R19b: Ausgetauschte Blöcke im Raytatouille-Backend – der Pfad eines importierten Systems
  wird am fremden Block geteilt (Ereignisse den Blöcken zugeordnet, Teilpfade A und B in einer
  Kopie des Systems), der Block wirkt auf die Strahlen, Raytatouille rechnet weiter; Felder
  (skalar entlang einer reellen Polarisationsrichtung, Rest in der PRT), OPL und PRT
  verkettet, zwei Polarisationen; für Strahlen- und Feldbilder. `replace_block` (Austausch mit
  Zuordnung der Sockets nach Richtung und Art). Evaluatoren und Registry im Kontext.
  Testsystem `tests/data/linnik_mini.rtt.json`. Tests W22, W23.

- R19a: Gitter als Probe – Block `fusion.grating` (`rtt_fusion.graph.grating`) mit den Sockets
  eines Spiegels: Beugungsordnungen als Kanäle aus einer Jones-Tabelle (R6, FourierGrating;
  `load_table` liest `raytatouille-result`-Dateien), Gittergleichung, PRT der Ordnung, Phase der
  Phasenschicht m·2πx/Λ, Ordnungen in derselben Kohärenzgruppe; `light.rotation_between`.
  Tests W19–W21.

- R18b: Felder im Raytatouille-Backend – ein Band in einen Detektor eines importierten Systems
  kann H tragen: Felder aus den aufgezeichneten Strahlen nach der letzten Fläche vor dem
  Detektor (PRT und Gewicht von Raytatouille, Brechzahlen aus dem OPL, zwei Polarisationen der
  unpolarisierten Quelle), Ausbreitung mit Fieldtracings Planer. Die Quellachsen werden
  geometrisch mitgeführt (`RayBundle.source_frame`), damit Drehung und Spiegelung des
  Strahlenbilds durch die Geometrie den Maslov-Index nicht verfälschen; Brechzahl des Mediums
  (`index`, `source_index`); Gauß-Beleuchtung (`gaussian_waist`), Bildfenster `half_size`,
  Plan im Kontext der Ausführung. Tests W17, W18.

- R18: Field Tracing auf Bändern – Darstellung H (`rtt_fusion.graph.field`: `FieldBundle`,
  Strahlen → Feld nach Fieldtracing ADR 0004, Feld → Strahlen, Bild aus Feldern mit Ausbreitung
  durch Fieldtracings Planer), Polarisation der Strahlbündel (Jones der Quelle, geometrische PRT,
  Ausgleich der Spiegel-Orientierung im Maslov-Index), `optics.aplanatic_lens`, Gauß-Quelle
  (`gaussian_waist`), Ausführung mit wählbaren Darstellungen (`Executor(available=…)`,
  `WITH_FIELDS`), Umwandlung an den Ports. fieldtracing bleibt optional (Import erst bei H).
  Tests W13–W16. Der Fall in W8 mit festem Transport H (abgelehnt) nutzt jetzt G, weil die
  Blöcke des analytischen Backends H annehmen.

- R17: Planer, Stufen 1–2 (`rtt_fusion.graph.planner`) – Fusionspfade auf Socket-Ebene,
  Darstellung je Licht-Band und Umwandlungen in Blöcken nach Tabelle 6.3 (auch Ketten; nach
  Phasenverlust keine kohärente Darstellung mehr), feste Transporte, verfügbare Darstellungen,
  Gültigkeits-Hook, „auto“ ohne P solange kohärent möglich, Warnung `plan.incoherent_merge`;
  Plan als Datenobjekt mit JSON-Form für den Node-Editor; die Ausführung plant vor dem Rechnen
  (`Executor.plan`). Tests W10–W12.

- R15: Ausführung des Arbeitsgraphen ohne Planer – `graph.light` (Strahlenbündel R mit
  Kohärenz-Kennung), `graph.execute` (Auswertung je Ausgang, Cache nach Inhalts-Hash,
  Stummschalten, Fehlercodes `exec.*`), `graph.imaging` (kohärentes Kamerabild: Amplituden je
  Kohärenzgruppe, Intensitäten über Gruppen), `graph.optics` (analytisches Backend mit ebenen
  Elementen), `graph.backend_rtt` (importierte Raytatouille-Graphen, auch nicht zielbare Pfade);
  Pilot W9 (Tests W4–W9).

- R14: Graph-Modell des Node-Workflows `rtt_fusion.graph` – Blöcke, Sockets (Licht: R/H/G/S/T/P,
  Daten: N, Q und benannte Typen), Bänder mit Transport, Bearbeitung (Verbinden, Einfügen auf ein
  Band, Austauschen mit erhaltenen Bändern, Stummschalten), Prüfung mit Diagnosecodes und
  Kreissuche auf Socket-Ebene, Format `rtt-fusion-graph`, Block-Typen aus `describe()`, Import aus
  den Pfaden eines Raytatouille-Systems; Tests W1–W3.

- L11: Fusionsplan aus Fieldtracing (Zweig `docs-fusion-plan`, Commit `3e0d5f8`) als
  `docs/fusionsplan.md` übernommen; Verweise angepasst.

- R13: Konzept Node-Workflow (freigegeben, E3) `docs/konzept-node-workflow.md` – Arbeitsgraph aus
  Blöcken, Sockets und Bändern als bearbeitbare Form des Planers, Kohärenz-Kennungen,
  Meta-Blöcke für Schleifen, Ort von Logik (RTT-Fusion / `rtt-fusion`) und GUI (Raytatouille
  Fusion), Vorschläge A1–A6 zur Adapter-Schnittstelle, Inventar aller Module, Stufen R14–R20.
  Vorschläge L1–L12 zu den offenen Punkten: ein G-Typ mit optionaler Trägerphase, Umrechnung der
  FFT-Normierung, Port-Typen R/H/P/M, `apply_many`/`operator`, Einfall am hinteren Port, Namen der
  Daten-Sockets, Streustatistik, maschinenlesbare Gültigkeit, Beistelldateien für große Daten,
  Kopplung GUI ↔ Bibliothek mit Formatskizze `rtt-fusion-graph`.

- R0: Gerüst (Regeln, Plan mit D1, D2, D10, D11), Konventionen, Schnittstelle der Adapter,
  Port-Typen `GriddedField` und `PlaneWaves` mit Umwandlung G ↔ S und Poynting-Leistung, CI mit
  den Löser-Modulen auf festen Commits.
- R1: FourierGrating-Adapter `rtt_fusion.adapters.fouriergrating` (Drehung der Koordinaten,
  kartesische Rekonstruktion mit FourierGratings Basen, Einfall als Überlagerung von δ = 0°/90°,
  Ports an oberer und unterer Grenzfläche) mit Konformitätstests F1–F5, darunter die Querprobe
  gegen den BWPM-Adapter.
- R2: BWPM-Adapter `rtt_fusion.adapters.bwpm` (Gitterfeld-Ports), bitgleich zu `bwpm.adapter`;
  Energie über `ports.power`, Querprobe mit FourierGrating über die Umwandlung G → S.
- R3: Pilot K1 – `rtt_fusion.couplings.grating_table` (Effizienzen je Ordnung aus FourierGrating,
  als `diffraction_efficiency` in ein Raytatouille-System) mit Test gegen Gittergleichung,
  Pfadtransmission und Energie; Raytatouille als Modul (CI baut es mit Eigen, nlohmann-json, TBB).
  Befunde für den Fusion-ADR in `docs/testfaelle.md`.
- R4: CliffordBem-Adapter `rtt_fusion.adapters.cliffordbem` (Einfall als Winkelspektrum, Fernfeld →
  Port-Spektren über Weyl), `couplings.focus.richards_wolf`, `ports.spectrum_power` und
  `PlaneWaves.solid_angle`; Tests C1–C3 und Pilot K3 (Teilchen im Fokus, Rückstreuung ins
  Objektiv). Befunde für den Fusion-ADR in `docs/testfaelle.md`.
- R5: ADR-Entwurf „Raytatouille Fusion“ für Raytatouille (`docs/adr-entwurf-fusion.md`): Scope,
  Gebiete und Ports, Darstellungen R/H/G/S/T, tabellierte Jones-Interaktion als Erweiterung von
  ADR 0025, Adapter mit Konformitätssatz, Modell und Pfade, Planung, Kohärenz, Cache, GPU;
  begründet mit den Befunden B1–B7 aus R1–R4 und BWPM.
- Fusion-ADR freigegeben (E1): Punkt 9 „`rtt-fusion` in C++“ mit drei Wegen für Adapter;
  Vorschläge zu Nummer, Zeitpunkt und eigenem ADR für die tabellierte Interaktion; Stufen R6, R7.
- R6: Prototyp der tabellierten Beugungsinteraktion `rtt_fusion.couplings.jones_table`
  (leistungsnormierte Jones-Matrix je Ordnung in kartesischer Basis, PRT-Matrix, kubische
  Interpolation, Erkennung von Rayleigh-Anomalien) mit Tests J1–J5 und Konvergenzmessung;
  ADR-Entwurf `docs/adr-entwurf-beugungstabelle.md`.
- R7: Sollwertdateien für den C++-Port (`tools/export_reference.py`, `reference/`, sechs Fälle mit
  unabhängigen Werten); Umwandlung Fernfeld → Spektrum und Halbkugel-Quadratur als Modul
  `rtt_fusion.convert` (der CliffordBem-Adapter nutzt sie).
- R8: SpeckleBem-Adapter `rtt_fusion.adapters.specklebem` für geschlossene Körper (Konjugation
  von ε, Einfall und Fernfeld wegen exp(+jωt), SI-Einheiten) mit Tests X1–X4: Mie für eine
  absorbierende Kugel, Vorzeichen der Absorption, Querprobe gegen CliffordBem, Überlagerung.
  CI baut SpeckleBem mit `pybind11<3` (`constraints-modules.txt`).
- CI: jedes Löser-Modul in einem eigenen Schritt; SpeckleBem ohne Isolation gegen pybind11 < 3;
  Issue-Entwurf für SpeckleBem `docs/vorschlaege/specklebem-pybind11.md`.
- R9: hp-FEM-Adapter für Gitter `rtt_fusion.adapters.hpfem` (`grating.jones` → kartesische
  Felder in den Port-Konventionen) mit Tests H1–H3: Fresnel (3e−15), Querprobe gegen
  FourierGrating mit allen Ordnungen (starke < 0,6 %, schwache < 3 %), Energie.
- R10: BioOptoMD-Datenadapter `rtt_fusion.adapters.biooptomd` (n(z)-CSV, Schichten nach
  BioOptoMDs Regel, optische Überschussdicke, Dipole aus dem Tracker, Beleuchtungsseite als
  Spiegelung) und Pilot K4 (SPR-Biosensor): de Feijter formunabhängig auf 0,07 %, Vergröberung
  auf 1 nm < 5e−4; Nachtrag zum Fusion-ADR (Datenports, weitere Querproben).
- CI: Löser-Module als Wheels in einem Cache (actions/cache); ohne Änderung der Pins entfällt der
  Bau der Module.
- E2: ADR-Entwurf tabellierte Beugungsinteraktion freigegeben.
- R11: C++-Prototyp von `rtt-fusion` (`cpp/`): Port-Typen, Umwandlungen, Ergebnisleser,
  `SolverAdapter`/`AdapterRegistry`; BWPM-Adapter in C++ gegen BWPMs Kern (FetchContent); Tests
  gegen die Sollwertdateien (C++1, C++2); CI-Job `cpp`.
- CI: Cache-Schlüssel ohne den Workflow (Änderungen an anderen Jobs bauen die Module nicht mehr
  neu); Version `v1` im Schlüssel für Änderungen der Bauschritte.
- R12: tabellierte Beugungsinteraktion in C++ (`DiffractionTable`: kubische Interpolation,
  Rayleigh-Anomalien, PRT-Matrix, Prüfung) mit Test C++3 gegen die Sollwertdatei; Leser für
  boolesche Werte.
- Phasenraum-Übergang `rtt_fusion.phasespace` (Feld → Husimi-Pakete, Kopplung in eine Gauß-Mode)
  für Scattuccino S9b; Tests PS1, PS2.
- `phasespace.field_to_packets(periodic=True)`: wrapping windows for periodic fields (BWPM ohne
  Absorberrand), Fenstergröße geprüft.

### Behoben

- Die Prüfung warnte bei jedem Bauteil aus der Bibliothek vor den Parametern, die `prepare_parts`
  ihm gibt (`rtt`, `runs`, `surfaces`, `location`, `element_type`; `graph.param_unknown`). Diese
  abgeleiteten Parameter gelten jetzt als bekannt; ein wirklich unbekannter warnt weiter (W64).
- Raytatouille-Backend: Ein Strahl galt als angekommen, wenn er alle Plätze des aufgezeichneten
  Pfads füllte. Raytatouille gibt aber auch einem Strahl, der am letzten Ereignis verloren geht,
  alle Plätze (`count = j + 2`). Knotenweise liefen so z. B. an der letzten Fläche eines Laufs
  abgeschattete Strahlen weiter (Linnik mit kleiner Objektivapertur: 289 statt 79). Jetzt zählt
  zusätzlich `lost_at == -1`, an allen vier Stellen. Die Sonderregel für Strahlen, die auf oder
  hinter der ersten Fläche eines Laufs starten, entfällt: Raytatouille meldet sie als verfehlt;
  sie war kein Unterschied zwischen ganzem Pfad und Teilpfad, sondern dieser Lesefehler (W43b).
- `system_from_model` las nur die oberste Ebene: Raytatouille-Blöcke in Gruppen fehlten im erzeugten
  System (das Zeichnen im CAD verlor sie). Gruppen zählen jetzt mit ihrer aktiven Variante, aufgelöst
  wie zum Rechnen (W61).
- `graph.branch_backend` prüfte die Durchgänge eines Raytatouille-Blocks gegen die Liste des Imports
  nach Block-ID; in einer Gruppe (`<Gruppe>/<Block>`) fand sie nichts. Jetzt zählen die Durchgänge,
  die der Block selbst hält (S2), bei älteren Modellen die Liste ohne den Pfad der Gruppen (W60).
- Geister durch gekrümmte Flächen (R27): durchlaufene Flächen wurden als `transmit` (ungebrochen)
  gerechnet, jetzt mit der Art des Vorwärtsdurchgangs (gebrochen); Test W52b mit Raytatouilles
  `ghost_singlet`.

