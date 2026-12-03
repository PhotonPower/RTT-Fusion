# Konventionen

Verbindlich für alle Ports und Adapter; sie sind die von Raytatouille (`docs/architecture.md`,
„Konventionen“, Commit `6078e55`) und gleich denen von Fieldtracing und BWPM.

## Einheiten, Koordinaten, Felder

- Längen in mm, Vakuumwellenlänge in µm, Wellenzahlen in 1/mm, Winkel in rad.
- Rechtshändig, Hauptrichtung +z. Felder ∝ exp(i(k·r − ωt)) (Zeitfaktor e^(−iωt)).
- k_z = √(ñ²k₀² − |k⊥|²) mit Im k_z ≥ 0 (Re k_z ≥ 0, falls Im k_z = 0); Regel für streifenden
  Einfall wie BWPM: |ñ²k₀² − |k⊥|²| ≤ 10⁻¹²·|ñ²k₀²| gilt als k_z = 0.
- Fresnel Convention A (Byrnes, arXiv:1603.02720v5, Gl. (6)): s = k_ein × N/|…| mit N ins
  zweite Medium, p = k̂ × s je Welle; TE = s, TM = p; bei senkrechtem Einfall r_p = −r_s.
- Verformung einer Probe (`hpfem.thermoelastic`): Höhen und Grenzflächenverschiebungen u_z in mm,
  zum Licht positiv (der Körper liegt bei z < 0, eine Hebung ist > 0); Schrumpf s > 0 verkürzt
  (Eigendehnung −s I). Änderung des optischen Wegs Δ(OPL) = ∫ [(dn/dT) ΔT + n ε_zz] dz für den
  einfachen Durchgang durch die durchsichtigen Schichten in mm, > 0 ein längerer Weg (ohne die
  Verschiebung ihrer Oberseite); ihr Brechzahlanteil `index_path` = ∫ (dn/dT) ΔT dz (#175 L2). Modulierte Heizung: Amplitude und Phasenverzögerung arg θ in Grad
  (T = T̄ + Re(θ e^(−iωt)), positiv: die Antwort folgt der Heizung später).
- Härtung (`material.curing`): Bestrahlungsstärke am Eingang in W/mm² wie jedes Bild, Dosen und
  Dosisparameter in mJ/cm² (die Einheit der Datenblätter; 1 J/mm² = 10⁵ mJ/cm²), Referenz-
  Bestrahlungsstärke in mW/cm². Umsatz p und linearer freier Schrumpf s dimensionslos (Bilder mit
  `unit` „1“), s > 0 schrumpft wie in `hpfem.thermoelastic`; ein Volumenschrumpf S_V gilt als
  3 s (kleine Dehnungen).
- Gefügtes Bauteil (`hpfem.bonded_part`): `height` ist u_z der von oben sichtbaren Fläche (Oberseite
  des Bauteils, daneben die der Klebschicht und des Substrats; Verschiebungen, nicht die Stufe der
  Geometrie), zum Licht positiv. Hub = mittlere u_z über die Oberseite des Bauteils (> 0: das
  Bauteil hebt sich zum Licht), Restverformung = u_z − Hub. `temperature_change` ΔT > 0 erwärmt
  die ganze Anordnung gegenüber ihrem spannungsfreien Zustand (Abkühlen nach dem Härten: ΔT < 0).
  Der absolute Hub ist auf den Boden des gerechneten Gebiets bezogen; `stroke_over_substrate_nm`
  auf die Substratoberseite am Rand des Gebiets.

## Höhenkarten auf Flächen

Eine Höhenkarte (`height_map`, Höhen in mm, Ausdehnung in mm) am Eingang `height` eines
`rtt.mirror` (#173) liegt in den lokalen Koordinaten x, y der Fläche, ihre Mitte auf dem Scheitel
plus `height_offset`. Höhen zeigen zum einfallenden Licht – wie die Ausgänge von
`hpfem.thermoelastic` und `kli.height_map` –, der Sag der Fläche ist −h (die lokale z-Achse eines
Raytatouille-Spiegels zeigt in Richtung des einfallenden Lichts). Eine gleichmäßige Höhe h wirkt wie
der um h zum Licht verschobene Spiegel (`drive` = −h); Test `tests/test_surface_height.py`.

## Schichtproben

Eine Probe aus durchsichtigen Schichten auf einem Substrat (#175 L2) ist ein Raytatouille-Element
`lens`: seine Flächen von oben nach unten (Oberseite der ersten Schicht, Grenzflächen, Oberseite
des Substrats, ggf. dessen Unterseite), seine Materialien die Schichten und das Substrat; importiert
ein Block `rtt.section`. Das Licht trifft zuerst die erste Fläche, die lokale z-Achse der Flächen
zeigt in Richtung des einfallenden Lichts (in die Probe). Die Reflexe sind explizite Pfade des
Systems und untereinander kohärent: Oberseite `{S1 reflect}`, Umlauf durch die Schicht
`{S1 refract, S2 reflect, S1 refract}`; Mehrfachreflexe nur als weitere Pfade, sonst vernachlässigt.

- Eingang `interfaces` (Datentyp `height_maps`, eine Liste von Höhenkarten von oben nach unten,
  wie `hpfem.thermoelastic.interfaces`): Karte k liegt auf der Fläche k des Blocks (Reihenfolge
  des Modellbaums) wie eine Höhenkarte nach #173 – Höhen zum Licht positiv, Sag −h,
  `height_offset` und `height_outside` des Blocks. Weniger Karten als Flächen: die übrigen bleiben;
  mehr: abgewiesen. (Eine Liste statt eines Parameters, der eine Fläche je Karteneingang nennt:
  so passt der Ausgang des thermoelastischen Blocks direkt.)
- Eingang `index_path` (`height_map`, mm, wie `hpfem.thermoelastic.index_path`): die Änderung des
  einfachen optischen Wegs durch die durchsichtigen Schichten allein durch die Änderung ihrer
  Brechzahl, Δ_n = ∫ (dn/dT) ΔT dz, > 0 ein längerer Weg. Die Dickenänderung steckt in den
  Grenzflächen (der Strahl nimmt n·Δd in der Geometrie selbst mit); der Ausgang `optical_path`
  (= Δ_n + Σ n Δd) würde sie doppelt zählen. Δ_n kommt einmal je Durchgang durch die Schichten auf
  den OPL eines Strahls, gezählt an der Fläche unter ihnen (`layer_bottom`, Vorgabe die zweite
  Fläche des Blocks): +Δ_n für jedes Ereignis dort, an dem der Strahl von oben ankommt, +Δ_n für
  jedes, an dem er sie nach oben verlässt; Wert am Auftreffpunkt in deren lokalen x, y. Reflexion
  an der Unterseite: 2 Δ_n, Reflexion an der Oberseite: 0. „Unten“ ist die Flächenachse, gerichtet
  vom Scheitel der ersten Fläche zu dem der unteren. Senkrechter Durchgang (Fehler θ²/2 bei
  Neigung θ in der Schicht); Reflexe an Grenzflächen zwischen zwei durchsichtigen Schichten bekommen
  nichts (`hpfem.thermoelastic` gibt nur die Summe über die Schichten). Test
  `tests/test_layered_sample.py`.

## Temperaturkarten und Thermoreflexion

Eine Temperaturkarte (`temperature_map`, Temperaturerhöhung ΔT in K, Ausdehnung in mm; #177) am
Eingang `temperature` eines `rtt.mirror` liegt wie eine Höhenkarte in den lokalen Koordinaten x, y
der Fläche, ihre Mitte auf dem Scheitel plus `height_offset` (dieselbe Verschiebung: beide Karten
einer geheizten Probe kommen aus demselben Block auf demselben Raster); außerhalb der Karte
ΔT = 0. Mit dem Thermoreflexionskoeffizienten C_TR (`thermoreflectance`, 1/K; > 0: die heiße
Stelle reflektiert mehr) ist R = R₀ (1 + C_TR ΔT); der Amplitudenfaktor √(1 + C_TR ΔT) wirkt auf
jede Reflexion an der Fläche (die Richtung wechselt die Seite der Flächenachse), am Auftreffpunkt
des Strahls. Mit C_φ (`thermoreflectance_phase`, rad/K; Stufe 2 von #177) wird der
Reflexionskoeffizient r zu r e^(iC_φ ΔT) (Zeitfaktor e^(−iωt): C_φ > 0 verzögert die Welle wie ein
längerer Weg); zusammen ist d(ln r)/dT = C_TR/2 + i C_φ. Die Phase ist bei jeder Wellenlänge
dieselbe und geht als optischer Weg C_φ ΔT λ/(2π) in den Strahl ein (λ Vakuumwellenlänge); bei
senkrechtem Einfall erscheint sie als Höhe −C_φ ΔT λ/(4π n), anders als eine echte Höhe
abhängig von λ – sie verschiebt die Streifen, nicht die Einhüllende eines Weißlicht-Korrelogramms.
C_TR und C_φ hängen nicht von Winkel, Polarisation und Wellenlänge ab. Bei modulierter Heizung ist die Karte eine Amplitude und wirkt
statisch. Test `tests/test_thermoreflectance.py`.

## Ports

Ein Port ist eine Ebene z = const mit

- Richtung +1 (Welle läuft in +z) oder −1,
- Medium ñ am Port (homogen in der Ebene),
- Vakuumwellenlänge,
- einer Darstellung des Felds:
  - **G Gitterfeld:** Querfeld (E_x, E_y) auf dem zentrierten Gitter
    x_m = (m − n_x//2)·dx, y_n = (n − n_y//2)·dy, Feld periodisch über das Fenster;
  - **S Ebene-Wellen-Spektrum:** Liste ebener Wellen (k_x, k_y, E_x, E_y), jede mit Phase 1 bei
    (x, y) = (0, 0) in der Port-Ebene; optional Ordnungen (n, m) bei periodischen Strukturen.

E_z folgt aus der Transversalität: E_z = −Richtung·(k_x E_x + k_y E_y)/k_z.

**Datenports** (N: Brechzahlprofil, Q: Dipole) tragen keine Leistung und keine Richtung, aber die
Wellenlänge, für die sie gelten, ihre Lage zur Bezugsfläche und die Streuung über Replicas.

**Kontinuierliche Spektren** (Strahl, Fernfeld eines Streukörpers) werden auf Quadraturrichtungen
diskretisiert; jede Welle trägt dann A(k̂)·dΩ und die Port-Daten das Gewicht dΩ (`solid_angle`).
Ihre Leistung ist (2π)²/k Σ |A|² dΩ (`ports.spectrum_power`).

**Leistung:** Poynting-Fluss durch den Port in z, bis auf den Faktor 1/(2ωμ₀):
je ebener Welle Re(k_z)·|E|² (|E|² mit E_z), evaneszente Wellen tragen nichts. Für G summiert
über das FFT-Spektrum (Parseval) und multipliziert mit dx·dy/N; für S ist es die Leistungsdichte
je Welle (Fläche 1). Umrechnung auf leistungsnormierte Strahlen von Raytatouille an der
Port-Grenze nach Fieldtracing ADR 0004 (folgt mit dem Strahlen-Port).

## Umwandlung G ↔ S

- G → S: FFT auf dem zentrierten Gitter, auf (0, 0) bezogen: Ẽ(k) = (1/N) Σ E(r) e^(−i k·r);
  Frequenzen 2π·numpy.fft.fftfreq (Rundung wie BWPM, wichtig am streifenden Einfall).
- S → G: E(r) = Σ Ẽ e^(i k·r) für Wellen auf dem Gitter; Wellen zwischen den Gitterfrequenzen
  sind im Fenster nicht periodisch und werden abgelehnt.

## Konventionen der Löser (Umrechnung nur im Adapter)

| Löser | Unterschied | Umrechnung |
| --- | --- | --- |
| BWPM | keiner | – |
| hp-FEM (Gitter) | SI-Meter; Rahmen x = Periode, y = Normale (Licht von +y), z = Rillen; Jones-Matrizen leistungsnormiert in ŝ = k̂ × ŷ (ẑ bei senkrechtem Einfall), p̂ = ŝ × k̂; Bezug am linken Zellrand und an den Stapelgrenzen | wie FourierGrating gedreht; kartesische Felder mit hp-FEMs Basis; Leistungsnormierung entfernen; Phasen auf x = 0 und die Port-Ebenen verschieben |
| BioOptoMD (Daten) | nm; Sensoroberfläche bei z = 0, Lösung z > 0; n(z) reell bei der λ des Laufs; Dipole (R_F, μ̂, d) | nm → mm; Beleuchtung von der Substratseite: z übernehmen, von der Lösung: spiegeln (z → −z, μ̂_z → −μ̂_z) |
| SpeckleBem | Zeitfaktor e^(+jωt) (passive Medien Im ε ≤ 0), SI-Meter, Phasenbezug der ebenen Welle am Netzursprung, Fernfeld E_s ≈ F e^(−jkr)/r | ε, Einfallsamplitude und Fernfeld komplex konjugieren; F[mm] = F[m]·10³; Amplitude am Körpermittelpunkt |
| CliffordBem | Längen in einer freien Einheit (hier 1 µm), ω = k₀; Einfall als Winkelspektrum mit Brennpunkt; Fernfeld E∞ mit E_s ≈ E∞ e^(ikr)/r | Einheiten; Brennpunkt = Port-Ursprung; Fernfeld → Port-Spektrum über Weyl, transversal projiziert |
| FourierGrating | Schichtung in y, Licht von oben (−y); x′ = x, y′ = z, z′ = −y (Drehung um x); Amplituden je Ordnung als (E·s, E·p) mit s = (γ, 0, −α)/|κ|, bei κ = 0 aber s = (0, 0, 1); Einfall A = cos δ·s_ein + sin δ·p_ein mit s_ein = (sin ψ, 0, −cos ψ) auch bei φ = 0; Phasenbezug lokal an der oberen bzw. unteren Grenzfläche; Längen in µm, Winkel in Grad | Felder kartesisch rekonstruieren, drehen; Einfall als Überlagerung zweier Läufe (δ = 0°, 90°) mit komplexen Gewichten |
