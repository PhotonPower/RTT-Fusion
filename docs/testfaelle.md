# Testfälle

Status: ✅ umgesetzt und grün, ◐ teilweise, ○ offen.

| Nr. | Prüfung | Referenz | Abnahme | Stufe | Status | Test |
| --- | --- | --- | --- | --- | --- | --- |
| P1 | Port-Typen: ebene Welle G ↔ S, Leistung, E_z | analytisch (Dispersionsrelation, Parseval) | < 1e−13 | R0 | ✅ | `test_ports.py` |
| F1 | FourierGrating-Adapter: einzelne Grenzfläche Luft/Glas, senkrecht und schräg (bis 69°), beliebiger Azimut, komplexe Polarisation | vektorieller Fresnel-Operator in Convention A (unabhängig aufgebaut) | < 1e−10 | R1 | ✅ | `test_adapter_fouriergrating.py` |
| F2 | Schichtstapel 2,1 / 1,8 + 0,05i / 1,45 auf Glas | Transfer-Matrix der tangentialen Felder (s, p getrennt), Phasenbezug an oberer und unterer Grenzfläche | < 1e−9 | R1 | ✅ | `test_adapter_fouriergrating.py` |
| F3 | Lamellengitter (Λ = 0,7 µm, n = 2,1/Luft), schräg mit Azimut | Gittergleichung k_x = k_x,ein + n·2π/Λ; Energieerhaltung über alle Ordnungen | < 1e−6 /mm bzw. < 1e−9 | R1 | ✅ | `test_adapter_fouriergrating.py` |
| F4 | Reziprozität (asymmetrischer, absorbierender Stapel, Vakuum beidseitig) | Transmission von beiden Seiten gleich | < 1e−10 | R1 | ✅ | `test_adapter_fouriergrating.py` |
| F5 | Querprobe FourierGrating gegen BWPM, Schichtstapel, 45° Azimut, 30° | BWPM-Adapter (zweiter Löser) und Transfer-Matrix | < 1e−9 | R1 | ✅ | `test_adapter_fouriergrating.py` |

| B1 | BWPM-Adapter in den gemeinsamen Port-Typen | `bwpm.adapter` direkt (bitgleich); Energieerhaltung über `ports.power`; Querprobe mit FourierGrating über G → S | bitgleich bzw. < 1e−12 / 1e−9 | R2 | ✅ | `test_adapter_bwpm.py` |

| K1 | Pilot: FourierGrating-Effizienzen als Tabelle im sequenziellen Tracer von Raytatouille (Lamellengitter Λ = 0,7 µm in Vakuum, λ = 0,6 µm, Ordnungen −1, 0, +1) | Gittergleichung; FourierGrating-Richtungen; Effizienzen; Energieerhaltung | Richtungen < 1e−12 (gegen Gittergleichung) bzw. 1e−9 (gegen FourierGrating), Pfadtransmission = Effizienz < 1e−12, Σ = 1 < 1e−9 | R3 | ✅ | `test_pilot_k1.py` |

| C1 | CliffordBem-Adapter: ebene Welle über den Adapter = Lösung von CliffordBem selbst (Phase am Port, Polarisation) | `ScatteringProblem.solve_plane_wave` | < 1e−7 | R4 | ✅ | `test_adapter_cliffordbem.py` |
| C2 | Kugel R = 0,25 µm, n = 1,5, λ = 0,6 µm (720 Dreiecke) | Mie (eigene Reihe, Bohren & Huffman); σ_sca = σ_ext | Mie < 4 % (Genauigkeit flacher Elemente), Energie < 2 % | R4 | ✅ | `test_adapter_cliffordbem.py` |
| C3 | Verschiebung des Teilchens: Port-Amplituden ändern sich um e^(i(k_ein − k_aus)·Δ) | analytisch | < 1e−5 | R4 | ✅ | `test_adapter_cliffordbem.py` |
| K3 | Pilot: Teilchen im Fokus eines Objektivs (NA 0,8), Rückstreuung ins Objektiv | Fokusfeld gegen `BeamField.focused`; Leistungsanteil gegen die Rechnung allein in CliffordBem | < 1e−10 bzw. < 1e−6; Anteil 3,70 % | R4 | ✅ | `test_pilot_k3.py` |

| J1 | Tabellierte Beugungsinteraktion: PRT-Matrix je Ordnung, P k_ein = k_m, Transversalität, Energie über alle Ordnungen bei beliebiger Polarisation | Energieerhaltung (verlustfreies Gitter) | < 1e−9 | R6 | ✅ | `test_jones_table.py` |
| J2 | Senkrechter Einfall ohne Basis-Entartung (TE ≠ TM) | FourierGrating direkt | anisotrop, keine Kopplung < 1e−12 | R6 | ✅ | `test_jones_table.py` |
| J3 | Leistungsnormierung | Effizienzen aus K1 (s, p, 0° und 4,6°) | < 1e−12 | R6 | ✅ | `test_jones_table.py` |
| J4 | Phasenbezug am Gitterursprung | verschobenes Gitter: Faktor e^(−i m 2π x₀/Λ) | < 1e−10 | R6 | ✅ | `test_jones_table.py` |
| J5 | Interpolation (kubisch) und Rayleigh-Anomalien | FourierGrating direkt an Kontrollpunkten | Tabelle 4 × 5 × 4: < 5e−3; Anomaliezellen erkannt | R6 | ✅ | `test_jones_table.py` |

| S1 | Sollwertdateien für den C++-Port (`reference/*.result.json`): G → S, Halbkugel-Quadratur, Richards-Wolf-Strahl, Fernfeld → Spektrum, Beugungstabelle, FourierGrating-Stapel | unabhängig: Einzelwelle, Σw = 2π, ∫cos θ dΩ = π, Strahlleistung (2π)²/k·π NA², Dipolleistung k·4π/3, Tabelle gegen FourierGrating direkt | Dateien aktuell, unabhängige Werte < 1e−12 (Tabelle 5e−3), Rundreise | R7 | ✅ | `test_reference_files.py` |

| X1 | SpeckleBem-Adapter (exp(+jωt)): absorbierende Kugel ε = 2,25 + 0,3i, Fernfeld | Mie | < 3 % | R8 | ✅ | `test_adapter_specklebem.py` |
| X2 | Vorzeichen der Absorption (falsche Konjugation wäre Verstärkung) | Mie: σ_ext, σ_sca, σ_abs | σ_abs > 0,2 σ_ext; σ_ext < 3 % | R8 | ✅ | `test_adapter_specklebem.py` |
| X3 | Querprobe SpeckleBem gegen CliffordBem, schräger Einfall, elliptische Polarisation, Port-Spektren vorn und hinten | zweiter BEM-Löser mit anderen Konventionen | < 4 % | R8 | ✅ | `test_adapter_specklebem.py` |
| X4 | Überlagerung zweier Einfallswellen (Operator wiederverwendet) | Summe der Einzellösungen | < 1e−6 | R8 | ✅ | `test_adapter_specklebem.py` |

| H1 | hp-FEM-Adapter: ebene Grenzfläche Luft/Glas, senkrecht, schräg, konisch | vektorieller Fresnel (Convention A) | < 1e−12 (gemessen 3e−15) | R9 | ✅ | `test_adapter_hpfem.py` |
| H2 | Querprobe hp-FEM gegen FourierGrating: Lamellengitter aus K1, 0°, 4,6°, 4,6° konisch (φ = 40°), komplexe Vektoramplituden aller Ordnungen | zweites rigoroses Verfahren | starke Ordnungen < 0,6 %, R±1 < 3 % | R9 | ✅ | `test_adapter_hpfem.py` |
| H3 | Energie über alle Ordnungen (verlustfrei) | Energieerhaltung | < 5e−3 | R9 | ✅ | `test_adapter_hpfem.py` |

| K4 | Pilot: SPR-Biosensor (Prisma 1,515 / Gold 50 nm / Adlayer n(z) aus BioOptoMD-Format / Wasser, 633 nm); Datenport N | FourierGrating-Adapter gegen Transfer-Matrix; de Feijter (Verschiebung ∝ ∫(n − n_w) dz); Linearität; Vergröberung der Schichten | < 1e−9; 0,5 %; 6 %; 1 % | R10 | ✅ | `test_pilot_k4.py` |

| C++1 | C++-Prototyp von `rtt-fusion`: G → S, E_z, Leistung, Halbkugel-Quadratur, Richards-Wolf-Strahl, Fernfeld → Spektrum | Sollwertdateien `reference/*.result.json` (R7) samt unabhängigen Werten | < 1e−13 bzw. Dateitoleranz | R11 | ✅ | `cpp/tests/test_reference.cpp` |
| C++2 | BWPM-Adapter in C++ (Weg 2: außerhalb gegen die Header gebaut, BWPM-Kern per FetchContent) über die Registry | BWPMs Sollwertdatei `bwpm3d_tilted`; Energie über `power` | 3e−16 bzw. 6e−15 | R11 | ✅ | `cpp/tests/test_bwpm_adapter.cpp` |

| C++3 | Tabellierte Beugungsinteraktion in C++ (`DiffractionTable`): kubische Interpolation, Anomalie-Erkennung, PRT-Matrix, Prüfung der Tabelle | Sollwertdatei `jones_table_lamellar` (Interpolation aus der gespeicherten Tabelle, PRT aus FourierGratings direkten Matrizen); Anomalie-Zellen wie J5 | Interpolation bitgleich (0), PRT 1e−16, P k = k_m 1e−16 | R12 | ✅ | `cpp/tests/test_diffraction_table.cpp` |
| W1 | Import des Linnik aus Raytatouille-Pfaden (Struktur `tests/data/linnik_structure.rtt.json`) | Graph aus dem Konzept, Abschnitt 4: Objektiv als ein Block, Probe als eigener Block, Strahlteiler teilt und vereinigt, Detektoren; Hin- und Rückweg je Objektiv | Blockarten, Sockets, Seiten, interne Abhängigkeiten, 13 Bänder; keine Fehler, kein Kreis | R14 | ✅ | `test_graph.py` |
| W2 | Prüfung des Graphen | Definitionen der Diagnosecodes (Darstellungen, Datentypen, Richtung, Mehrfacheingang, Kreis auf Socket-Ebene, unbekannte Typen und Parameter) | je Fall genau die erwarteten Codes; Resonator = Kreis, Hin- und Rückweg ≠ Kreis | R14 | ✅ | `test_graph.py` |
| W3 | Bearbeitung und Format | Austausch Spiegel → Gitter mit erhaltenen Bändern, Einfügen auf ein Band, Stummschalten; `rtt-fusion-graph` | Bänder erhalten; JSON-Rundreise bitgleich, Version 2 und fremde Formate abgelehnt | R14 | ✅ | `test_graph.py` |
| W4 | Pilot W9: Michelson mit ebenen Elementen, Referenzspiegel um θ = 1 mrad gekippt (eigenes analytisches Backend `graph.optics`) | Zwei-Strahl-Interferenz ebener Wellen: Streifenabstand λ/sin 2θ auf einem Detektor senkrecht zu einem Strahl, Kontrast 1 | Abstand < 1e−6 rel., Kontrast 1 ± 2e−3 | R15 | ✅ | `test_execute.py` |
| W5 | Pilot W9: Wegunterschied δ = 0, λ/8, λ/4 | I = 2 I_Arm (1 + cos 2k₀δ), I_Arm = |r t|² = 1/4 | < 1e−3 absolut | R15 | ✅ | `test_execute.py` |
| W6 | Energie (δ = λ/8, Interferenzterm 0) | ∫I dA = 2 I_Arm π R² | < 5e−3 rel. | R15 | ✅ | `test_execute.py` |
| W7 | Kohärenzgruppen | zwei Wellenlängen bzw. zwei Feldpunkte: Bild = Summe der Einzelbilder (inkohärent) | < 1e−12 | R15 | ✅ | `test_execute.py` |
| W8 | Ausführung: Cache, Stummschalten, Fehler | Definitionen (nur Nachfolger neu, stummer Spiegel lässt durch → nur Arm A, I = I_Arm; Codes) | exakt | R15 | ✅ | `test_execute.py` |
| W10 | Planer, Entscheidungstabellen (R17) | Regeln aus Fusionsplan 7.2/7.3 und Tabelle 6.3 mit der vorläufigen Kosten-Rangfolge; je Fall ausgerechnet im Test: auto → R; nur-H-Detektor → Umwandlung R→H im Block davor; fester Transport bleibt; nicht verfügbar → `plan.representation_unavailable`; Kette G→H→R; P→H unzulässig (`plan.no_operator`); Gültigkeits-Hook; geteilter Eingang summiert die Anforderungen; inkohärente Vereinigung warnt; R30f: hinter einem Spektrum (Block, der S macht, festes S) zwischen nativen Blöcken S ohne Umwandlung, bei Strahlen, gemischten Eingängen, Blöcken ohne S, abgelehnter Gültigkeit und ohne `native` nach Kosten | exakt (Wahl, Operatoren, Kosten, Codes) | R17 | ✅ | `test_planner.py` |
| W11 | Planer, Topologie am Linnik | Konzept Abschnitt 4: zwei Arme (Probe, Referenz) treffen sich an der Kamera | 2 Pfade zur Kamera, je einer über Probe und Referenz, alle ab der Quelle; Grenze der Pfadzahl meldet `plan.paths_truncated` | R17 | ✅ | `test_planner.py` |
| W12 | „auto“ wie R15 | Abnahme R17: bei „auto“ alle Bänder R, keine Umwandlung (Linnik mit R bzw. allen Darstellungen verfügbar; Michelson der Ausführung); W4–W9 unverändert | exakt | R17 | ✅ | `test_planner.py`, `test_execute.py` |
| W13 | Fokus einer aplanatischen Linse (NA 0,5, f = 2 mm) über ein H-Band | Richards-Wolf (Bessel-Integrale, Fieldtracing `focus.richards_wolf`), x-polarisiert | Spitze 2e−3 rel., Bild < 5e−3 der Spitze (gemessen 1,2e−3) | R18 | ✅ | `test_field.py` |
| W14 | Gauß-Strahl w₀ = 50 µm nach z = 0,5 / 1 / 2 z_R über ein H-Band | I = I₀ (w₀/w)² exp(−2r²/w²); Leistung π w₀² I₀/2 | < 2e−2 der Spitze (gemessen ≤ 1e−2); Leistung 1e−2 | R18 | ✅ | `test_field.py` |
| W15 | Michelson mit Gauß-Strahl, Band Strahlteiler → Kamera als H; alle Bänder H; Arm B um 2 mrad gekippt | Mitte H/R = 1/(1 + (L/z_R)²) mit L = 6 mm; δ = λ/8 halbiert die Intensität (W5); Hin- und Rückwandlung an den Spiegeln ändert nichts; gekippter Arm wie R | 3e−3; 2e−3; 1e−6 rel.; 3e−2 der Spitze | R18 | ✅ | `test_field.py` |
| W16 | Strahlen → Feld → Strahlen ohne Ausbreitung | Strahlenbild unverändert (Definition) | < 2e−3 der Spitze | R18 | ✅ | `test_field.py` |
| W17 | Paraboloid f = 100 mm, D = 2 mm (Raytatouille m6/paraboloid_f50), Band in den Fokus-Detektor als H | Airy-Muster [2 J₁(v)/v]², Spitze P π NA²/λ² mit P = π; Strahlenbild (R) im Fokus dunkel | normiert < 2e−3 (gemessen 5e−4); Spitze 1e−2 | R18b | ✅ | `test_field_rtt.py` |
| W18 | Michelson (Raytatouille m0, Testspiegel 2 mrad, EPD 1 mm, Gauß-Beleuchtung w = 0,5) mit H in die Kamera | Strahlenbild W9 bis auf Beugung über 50 mm ≪ z_R; gleiche Leistung | beleuchteter Bereich < 0,12 der Spitze (gemessen 0,088); Leistung 2e−2 | R18b | ✅ | `test_field_rtt.py` |
| W19 | Gitter-Block mit der Jones-Tabelle aus R6 (Lamellengitter Λ = 0,7 µm, λ = 0,6 µm), Einfall 0°, 3°, −2° | Gittergleichung sin θ_m = sin α + mλ/Λ; bei 0° gleiche Leistung in ±1 (symmetrisches Profil) | 1e−9; 1e−9 rel. | R19a | ✅ | `test_grating.py` |
| W20 | Interferenz der Ordnungen 2 µm hinter dem Gitter | Intensität periodisch mit Λ: Anteile bei 1/Λ (0 mit ±1) und 2/Λ (−1 mit +1), dazwischen nichts | Spitzen 1e−2 rel.; Rest < 5 % der Spitzen | R19a | ✅ | `test_grating.py` |
| W21 | Arbeitsgraph: Spiegel → Gitter mit `replace_node`; H-Band ins Gitter | Bänder bleiben, Graph rechnet; H wird am Port zu Strahlen, gleiche Ordnungen | Bänder gleich; Richtungen 1e−9 | R19a | ✅ | `test_grating.py` |
| W22 | Linnik-Arm mit idealen Linsen (`tests/data/linnik_mini.rtt.json`), Probe ersetzt durch eine Tabelle „Spiegel“ (Ordnung 0, J = −I) | Bild des ganzen Pfads mit dem Spiegel (Definition) – Strahlen und Felder | 1e−9 bzw. 1e−3 der Spitze | R19b | ✅ | `test_grating_rtt.py` |
| W23 | Derselbe Linnik, Probe dünnes sinusförmiges Phasengitter (φ₀ = 1, Λ = 10 µm, Ordnungen −1, 0, 1) | Raman–Nath: I/I_Spiegel = J₀² + 4J₁² sin²(K′x); Mittel J₀² + 2J₁², Extreme J₀² und J₀² + 4J₁², Periode MΛ/2, kein Anteil bei 1/(MΛ) | 5e−3 absolut; Periode 1e−2; Anteil < 2 % | R19b | ✅ | `test_grating_rtt.py` |
| W24 | Sweep über den Wegunterschied δ (Spiegel B, 9 Werte über λ/2), Messgröße Bildmitte | I(δ) = 2 I_Arm (1 + cos 2k₀δ) (W5); Quelle nur einmal gerechnet (Cache) | 2e−3 absolut; exakt | R20 | ✅ | `test_meta.py` |
| W25 | Replikate über δ gleichverteilt über eine Periode; Optimierung von δ in [λ/4, 3λ/4] | Mittel 2 I_Arm; Maximum bei δ = λ/2 | 2e−3; 1e−3 λ | R20 | ✅ | `test_meta.py` |
| W26 | Gitter-Block mit FourierGrating (Lamellengitter der Sollwertdatei, λ = 0,6 µm, TE, Einfall 0° und 3°), Tabelle vom Block gebaut | FourierGrating direkt (`direct_jones`, ohne Tabelle und Interpolation) | 1e−4 rel. (gemessen ~1e−6) | R19d | ✅ (ohne FourierGrating übersprungen) | `test_grating_fg.py` |
| W27 | Dasselbe Gitter, reflektierte und transmittierte Ordnungen | verlustfrei: Σ R_m + Σ T_m = 1 | 1e−5 (gemessen 3e−7) | R19d | ✅ (ohne FourierGrating übersprungen) | `test_grating_fg.py` |
| W28 | Sweep der Verschiebung (`offset`) des Testspiegels im Michelson aus Raytatouilles Referenzen, gleiche Arme | Zwei-Strahl-Interferenz: Periode λ/2 in der Verschiebung, Kontrast 1 | Periode 1e−3 rel., Kontrast 1e−2, Rest 1e−3 | R20b | ✅ (ohne Raytatouille übersprungen) | `test_meta.py` |
| W29 | Strahlen einer aplanatischen Linse (NA 0,8) als Winkelspektrum | Richards–Wolf (`couplings.focus`, Gauß–Legendre, ohne Strahlen); Leistung der Strahlen = Quelle; `spectrum_power` = k·Σ P | Feld 2e−3 nach Leistungsnormierung, |Faktor| 1e−3, Phase +i (das −i der Debye-Darstellung); Leistung 1e−3 | R19c | ✅ | `test_particle.py` |
| W30 | Pilot K3 im Graphen: Quelle → Linse → Teilchen (R = 0,25 µm, n = 1,5) | Rückstreuung in die NA / Einfall allein in CliffordBem (`BeamField.focused`, Fernfeld, ohne Adapter), gleiches Netz | 5e−3 rel. (gemessen 2,3e−3); Anteil ≈ 3,9 % | R19c | ✅ (ohne CliffordBem übersprungen) | `test_particle.py` |
| W31 | Ebene Welle auf die Kugel, Rückstreuung in den Halbraum | Mie (`tests/mie_reference.py`); Fehler flacher Dreiecke ∝ 1/N, Richardson über 720 und 1280 Dreiecke | feines Netz 5e−2, konvergierend, extrapoliert 1,5e−2 (gemessen 7e−3) | R19c | ✅ (ohne CliffordBem übersprungen) | `test_particle.py` |
| W32 | `display.image` an der Kamera, `display.plot` an einem Sweep | Definition: Bild bzw. Messgröße über den Werten unverändert | exakt | R21 | ✅ | `test_display.py` |
| W33 | `display.beam` am Ausgang einer kollimierten Quelle (r = 0,3 mm, I₀ = 2), Strahlen bzw. Gauß-Feld (w = 0,12 mm) | Mitte I₀ (bzw. I₀ e^{−2r²/w²} an den Pixelmitten), Leistung π r² I₀ | 1e−2; 3e−2 | R21 | ✅ | `test_display.py` |
| W34 | Fortschritt und laufende Blöcke bei einem Sweep | monoton in [0, 1], eine Meldung je Wert mit dem Parameter, laufende Blöcke gemeldet | exakt | R21 | ✅ | `test_display.py` |
| W35 | Phasenschieber (`meta.sweep`) mit `drive` → Spiegel B, `observe` ← Kamera, analytischer Michelson | I(δ) = 2 I_Arm (1 + cos 2k₀δ); Graph kreisfrei; Parameter zurückgesetzt | 2e−3 | R22 | ✅ | `test_meta.py` |
| W36 | Phasenschieber am Testspiegel des Raytatouille-Michelson | Periode λ/2, Kontrast 1; gleich der Verschiebung `offset` entlang der Flächennormalen | 1e−3; 1e−2; 1e−9 | R22 | ✅ (ohne Raytatouille übersprungen) | `test_meta.py` |
| W37 | Zweiter Lauf, Änderung an Spiegel B, andere Einstellung (analytischer Michelson mit Darstellung und Sweep) | Definition: nichts neu, nur B und Nachfolger veraltet und neu gerechnet, sonst alles veraltet | exakt | R23 | ✅ | `test_cache.py` |
| W38 | Speichergrenze des Ergebnisspeichers | Grenze eingehalten, die am längsten nicht benutzten zuerst verdrängt, Warnung | exakt | R23 | ✅ | `test_cache.py` |
| W39 | PA1: Import über Modell und Abrollen; Version 1 → Modell → Datei Version 2 → Socket-Form (alle Testsysteme, Michelson mit Sonde und Antrieb) | Socket-Graph des Imports vor R24 (`tests/data/import_v1`, erzeugt auf `main` b0e3799); Michelson-Bild bitgleich | exakt | R24 | ✅ | `test_topology.py` |
| W40 | PA2: Michelson aus Ports, einer Verbindung je Arm und zwei Ästen; nur Ast A; Linnik-Import | I = 2 I_Arm (1 + cos 2k₀δ) wie W5; nur Ast A: I_Arm ohne Interferenz, Arm B nicht gerechnet; Objektive mit 2 Verbindungen statt 4 Bändern | 1e−3 absolut; exakt | R24 | ✅ | `test_topology.py` |
| W41 | PA10: Modell ohne Ast, Detektor ohne Ast, Ast über `none`, über einen Port ohne Verbindung, ohne Detektor, doppelt, zwei Verbindungen an einem Port | `graph.no_branch`, `graph.branch_impossible`, `graph.branch_duplicate`, `graph.port_links`; nichts wird gerechnet | exakt | R24 | ✅ | `test_topology.py` |
| W42 | Abrollen: zufällige Äste mit Mehrfachbesuchen über einer Kette (40 Fälle, Seeds), gezielter Fall mit Zusammenführung | Licht, das seinen Weg aufzeichnet: am Detektor genau die Liste der Äste, jeder einmal; Socket-Graph ohne Kreis, ein Band je Eingang | exakt | R24 | ✅ | `test_topology.py` |
| W43 | R25: knotenweise gegen ganze Pfade – Michelson W18 (R und H), Michelson W9 mit Strahlen hinter dem gekippten Teiler, Paraboloid W17 (H, Pfad „auto“), Linnik (R und H), Linnik mit Phasengitter als Probe (R19b) | Bilder und Leistung der Ausführung über ganze Pfade (R15/R18b/R19b, selbst gegen analytische Werte geprüft) | 1e−9 rel. (gemessen ≤ 3e−10), W9-Fall 1e−12 | R25 | ✅ | `test_nodewise.py` |
| W43b | Strahlen, die am letzten Ereignis eines Laufs verloren gehen: Objektiv des Linnik mit Apertur 0,05 mm (ein Lauf aus einem Ereignis) | knotenweise dasselbe Bild wie am Stück; die Apertur schneidet (weniger Licht als offen) | 1e−9 | R25 | ✅ | `test_nodewise.py` |
| W44 | R25: Ast des Modells, der kein Systempfad ist (umbenannter Arm, nur ein Arm); Ast durch einen Block auf einem Weg, den kein Systempfad nimmt | knotenweise automatisch, gleich dem ganzen Pfad dieses Arms; `graph.branch_backend` vor dem Rechnen | 1e−9 rel.; exakt | R25 | ✅ | `test_nodewise.py` |
| W45 | R26: Konvention der Posen | R = Rx·Ry·Rz wie scipy „XYZ“ (intrinsisch); Pose eines Elements wie Raytatouille es kompiliert (Rotation, Lage); Umkehrung, Verkettung; Eingang `pose` an jedem Lichtblock | 1e−14 / 1e−12 | R26 | ✅ | `test_poses.py` |
| W46 | PA7: ganzer Michelson (W4) starr bewegt, zufällige Pose (3 Seeds) | Bild und Leistung unverändert | 1e−9 rel. | R26 | ✅ | `test_poses.py` |
| W47 | PA8: Spiegel B über den Eingang `pose` (Sweep, Komponente rz) bzw. `pose_offset` um α gekippt; Raytatouille-Referenzspiegel über seine Pose gekippt; dz der Pose gegen den Antrieb (W35); Treiber addieren; Pose eines Teilabschnitts | Streifenabstand λ / sin 2α (analytisch 1e−6, Raytatouille 1e−2); dz = Antrieb; Summe der Treiber; `exec.pose` | 1e−6 / 1e−2 / 1e−12 | R26 | ✅ | `test_poses.py` |
| W48 | PA9: Partikel (CliffordBem) verschoben | Operator-Speicher: keine neue Vorbereitung; Ergebnis neu gerechnet, gleich dem mit frischem Operator | Vorbereitungen exakt; Ergebnis 1e−12 rel. (Rundung paralleler Summen) | R26 | ✅ | `test_poses.py` |
| W49 | Prüfung der Verbindungen: Quelle – Linse – Detektor, gezielt verstellt; alles starr bewegt | `graph.port_facing`, `graph.port_behind`, `graph.port_aperture`, `graph.port_near_field`, `graph.port_tilt` (nur H); starr bewegt keine Meldung | exakt | R26 | ✅ | `test_poses.py` |
| W50 | PA3: Platte n = 1,5 aus zwei Grenzflächen-Knoten, Äste bis Umlauf N vom Nutzer eingetragen (N = 0, 1, 2, 5), reflektiert über den Teiler; ohne einen Ast; 25 Umläufe | Teilsummen der Airy-Reihe (Fresnel bei senkrechtem Einfall, Phase 2k₀nd je Umlauf), durchgelassen und reflektiert; ohne Ast genau dieses Glied weniger; R + T → 1 | 1e−9 rel.; Energie 1e−11 | R27 | ✅ | `test_roundtrips.py` |
| W51 | PA4: allgemeiner Teiler, alle vier Ports nacheinander beleuchtet, drei Paare (r, t) | S unitär (Energie), S = Sᵀ (Reziprozität), r t* + t r′* = 0; Leistung über zwei Ports = Eingang | 1e−12 | R27 | ✅ | `test_roundtrips.py` |
| W52 | Geist in Raytatouille-Abschnitten: Ast mit Reflexion an B.S1 und A.S2 (Kanal `ghost:…`), knotenweise | Raytatouilles ganzer Pfad mit denselben Ereignissen; Leistung ρ = R(B.S1)·R(A.S2) (Raytatouille M4 `ghost_plates`); falsche Parität, fremde Fläche: `graph.branch_backend` | 1e−9 | R27 | ✅ | `test_roundtrips.py` |
| W52b | Geist durch gekrümmte Flächen: plankonvexes Singlett (Raytatouille M4 `ghost_singlet`), reflektiert an L.S2, dann an L.S1, knotenweise | Raytatouilles Pfad mit denselben Ereignissen (die durchlaufenen Flächen brechen) | 1e−9 | S4 | ✅ | `test_roundtrips.py` |
| W53 | PA5 (auf/zu): Michelson mit dem Spiegel von Arm B in einer Gruppe, auch verschachtelt; Block relativ zur Gruppe; Sweep auf den Eingang `pose` der Gruppe und auf einen exportierten Parameter (`armB.tilt`); Datei Version 2 mit Gruppen; Fehler | dasselbe Modell ohne Gruppe (bitgleich bzw. 1e−9); Streifenabstand λ / sin 2α wie W47; `graph.group_branch`, `graph.group_ports` | exakt / 1e−9 / 1e−6 | R28 | ✅ | `test_groups.py` |
| W54 | PA6: Gruppe „Objektiv“ mit den Varianten dünne Linse f und Paar f₁, f₂ im Abstand d | äußere Verbindungen und Ports unverändert; Steigung −h/f mit f bzw. f₁f₂/(f₁ + f₂ − d) (Matrixoptik) | 1e−12 | R28 | ✅ | `test_groups.py` |
| W55 | PA5 (verdichtet): Platte aus zwei Grenzflächen als Gruppe mit drei Umläufen als innere Äste, verdichtet zu Tabellen ebener Wellen (σ ≤ 0,2, 5 × 5); Richtungen auf dem Gitter (senkrecht, s und p, beide Achsen), dazwischen (5 … 33 Stützstellen), Gruppe bewegt, nur zwei der Umläufe genannt, Linse in der Gruppe, Datei | dieselbe Gruppe aufgelöst; zwischen den Gitterpunkten fällt der Fehler mit der Schrittweite; Tabelle bleibt im Operator-Speicher; `exec.condense` für die Linse | 1e−10 auf dem Gitter; < 1e−4 bei 33; exakt | R29 | ✅ | `test_condense.py` |
| W56 | Marken nach dem Lauf: Teiler mit zwei Kameras, nur eine gezeigt | `status(wanted=…)`: der Teiler aktuell (sein Weg zur anderen Kamera wird nicht gebraucht), die andere Kamera ohne Marke; ohne `wanted` zählt jeder verbundene Ausgang; nach einer Änderung veraltet | exakt | R23 | ✅ | `test_cache.py` |
| W57 | S1 (ADR Nachtrag 1): Import → `system_from_model` für alle Testsysteme und drei Referenzsysteme von Raytatouille (`feature_tour` mit jedem Modellelement, `calcite_walkoff` mit Kanälen ordentlich/außerordentlich, `fresnel_bk7` mit „auto“-Pfad); jeder Baumknoten einmal; eine Änderung im Block; entfernte Äste | die importierte Datei (kanonisches JSON); die Änderung steht im System; kein Pfad ohne Ast | exakt | S1 | ✅ | `test_system_in_model.py` |
| W58 | S2: Rechnen mit dem aus dem Workflow erzeugten System – Michelson (R, H), Paraboloid (H), Linnik, Platten mit Geisterpfad, Gitterprobe (R19b); Kippung des Testspiegels im Workflow; eigener Ast aus bekannten Durchgängen | Bilder mit der importierten Datei (Graph ohne die gehaltenen Daten); Bild derselben Kippung in der Datei; der Ast wird ein Pfad und läuft am Stück wie der Arm | 1e−12 | S2 | ✅ | `test_compute_from_model.py` |
| W59 | S4: Teiler, Spiegel und Kamera des Michelson durch Bauteile der Bibliothek mit denselben Werten ersetzt; Linse eines Singletts ersetzt; Kippung eines neuen Spiegels; Durchgänge der Bauteile aus ihren Ports | Bilder der importierten Systeme (Datei); Bild derselben Kippung in der Datei; reflektiert auf derselben Seite, sonst durchgelassen, Linse in beiden Richtungen gebrochen | 1e−12; exakt | S4 | ✅ | `test_parts.py` |
| W60 | Raytatouille-Blöcke in einer Gruppe (wie der Node-Editor sie bildet): Objektiv und Probe des Linnik, mit den Durchgängen in den Blöcken (S1) und mit der Liste eines älteren Imports | Prüfung ohne Fehler; Kamerabild wie ohne Gruppe | 1e−12 | S4 | ✅ | `test_groups.py` |
| W61 | Abschnitt → Gruppe (`section_to_group`): ein Raytatouille-Abschnitt aus mehreren Elementen wird eine Gruppe mit einem Block je Element (Feature-Tour, Linnik mit zweiteiligem Objektiv) | dasselbe System wie vorher (exakt, auch über die Datei); Kamerabild wie ohne Umbau; ein Element allein und Nicht-Abschnitte abgelehnt | exakt / 1e−12 | Nachtrag 1 | ✅ | `test_groups.py` |
| W62 | `apply_many` (L4, O1) in allen fünf Adaptern | gleich `apply` je Einfall: FourierGrating 20 zufällige Einfälle, BWPM bitgleich, CliffordBem mit und ohne Recycling (20 Einfälle; mehrere Threads summieren die H-Matrix in wechselnder Reihenfolge) und SpeckleBem auf die Toleranz des Lösers | 1e−12 / 1e−6 | L4 | ✅ | `test_adapter_*.py` |
| W62b | Aufrufer mit `apply_many` (L4, O2): Bündel an einem Partikel in einem Aufruf; Jones-Tabelle mit einem Aufruf je Wellenlänge | Partikel: jedes Bündel wie allein auf die Toleranz des Lösers, Protokoll „apply_many, 2 incidence(s)“; Tabelle bitgleich zu `direct_jones` je Punkt | 1e−6 / bitgleich | L4 | ✅ | `test_particle.py`, `test_jones_table.py` |
| W63 | Einfall von hinten (L5) bei CliffordBem und SpeckleBem: Kugel mittig zwischen den Ports | Spiegelbild des Einfalls von vorn (Wellen, Felder, Leistung); falscher Port abgelehnt | 1e−4 (CliffordBem, Netz spiegelsymmetrisch) / 2e−2 (SpeckleBem, Netz) | L5 | ✅ | `test_adapter_cliffordbem.py`, `test_adapter_specklebem.py` |
| W64 | Ein neues System ohne Import (`new_system`): Quelle mit Standard-Einstellungen, Blende und Detektor aus der Bibliothek; dazu eine eingefügte Linse und eine geänderte Wellenlänge | gültiges Raytatouille-System, Bild mit der Leistung des Bündels; gespeichert und wieder importiert dasselbe Bild wie aus dem Modell | 1e−12 | Nachtrag 1 | ✅ | `test_parts.py` |
| W65 | Bild eines Flecks, der kleiner als ein Pixel ist (Fokus auf ±5 mm, 32 Pixel); passendes Fenster; Dunkelheit durch Interferenz | Warnung mit Fensterwert; mit dem vorgeschlagenen Fenster keine Warnung und die Leistung im Bild; passendes Fenster und gegenphasige Kopien (dunkel, gut abgetastet) ohne Warnung | Leistung 10 % | R15 | ✅ | `test_field.py` |
| W66 | Workflow-Dokument (`graph.workflow`, CAD ADR 0010 W1a): Modell mit Sockets und Ports, Bibliothek, Diagnosen und Plan; Felder vom Lieferanten, von der Engine übernommen (auch in Gruppen); Blockzustände je Block des Modells | vollständig, JSON-fähig; Felder beim zweiten Durchlauf gleich; Zustände zusammengefasst (lokal geprüft: bytegleich zum bisherigen Plugin-Code für Linnik und Feature-Tour mit Gruppe) | exakt | ADR 0010 | ✅ | `test_workflow_document.py` |
| W67 | FourierGrating-Adapter mit der S-Matrix (L4 O3, FG `Simulation.smatrix`): `apply_many` je Richtung und mit `bloch` je Bloch-Familie | je Richtung: kein `solve`, ein Eigenproblem für beide Polarisationen, gleich `apply` samt Ordnungsnummern; mit `bloch`: ein Eigenproblem für die Familie, gleich `apply` bis auf den Trunkierungsfehler | 1e−12 / 2e−2 | L4 | ✅ | `test_adapter_fouriergrating.py` |
| W68 | Port-Daten (`rtt_fusion.portdata`, CAD ADR 0010 D4, W2a): Strahlbündel (auch NaN, ±∞, Unterlauf), Feldbündel mit Fieldtracings Feldklasse, ebene Wellen, gerasterte Felder, Bilder, Listen und Dicts über Dateien | bitgleich zurück; Handle reines JSON (ohne NaN); fremde Klassen, Dateien außerhalb des Ordners, fremdes Format abgelehnt; Arrays wahlweise schreibgeschützt gemappt | bitgleich | ADR 0010 | ✅ | `test_portdata.py` |
| W69 | Fremde Blöcke (`graph.remote`, CAD ADR 0010 D2/D3, W2b): Blocktypen als JSON; Quelle → dünne Linse → Detektor mit der Linse als Block eines anderen Prozesses (Port-Daten, Anfrage durch einen JSON-Kanal) | Typen gleich (ohne Port-Rahmen); Bild bitgleich zum lokalen; nur JSON-fähige Einstellungen gehen hinüber; keine Dateien bleiben; Fehler des Lieferanten als Fehler des Blocks | bitgleich | ADR 0010 | ✅ | `test_remote_blocks.py` |
| W70 | Lieferanten im Workflow-Dokument (CAD ADR 0010 D7): ein Block eines Plugin-Typs; danach ohne das Plugin | Dokument vermerkt Plugin und Version, Bibliothek nach Plugin gruppiert; ohne Plugin `graph.provider_missing` mit Plugin und Version, Block mit Daten erhalten, Vermerk bleibt; ohne Vermerk wie bisher `graph.node_type_unknown` | exakt | ADR 0010 | ✅ | `test_workflow_document.py` |
| ST3 | `fg.stack` mit Feldern (H, Stufe F4b): kollimierter Strahl auf Grenzfläche (20°) und Bragg-Stapel (25°); Fokus NA 0,1 auf einem Bragg-Stapel (Wellenausbreitung, Gitterfeld); Verbindung mit Transport H im Graphen | R, T wie die Transfermatrix bei seinem Winkel; im Fokus wie der Strahlpfad (exakt je Strahl) und die Transfermatrix je ebener Welle des Spektrums; R + T = 1 | 2e−5; Fokus 5e−5, Energie 1e−4 | ADR Gitter/Stapel | ✅ | `test_stack_fields.py` |
| GF1 | Gitter als Feldoperator (Stufe F1): kollimierter Strahl (Radius 0,15 mm, 10°, TM) auf ein Lamellengitter, exakter Weg | Leistung je Ordnung = Effizienz der ebenen Welle (`fouriergrating.solve`); jede Ordnung ein Feld mit dem Träger k_c + nK; Energie | 2e−5; Energie 3e−5 | ADR Gitter/Stapel | ✅ | `test_grating_field.py` |
| GF2 | dasselbe mit Radius 0,15 und 0,3 mm, interpolierter Übertrag | die Abweichung von der ebenen Welle sinkt mit dem breiteren Strahl | < 2e−5 | ADR Gitter/Stapel | ✅ | `test_grating_field.py` |
| GF5 | Linnik (`linnik_mini`) mit dielektrischem Phasengitter als Probe (Λ = 10 µm, Ordnungen −1, 0, 1), knotenweise, Gitter mit Strahlen und mit Feldern auf beiden Verbindungen (Stufe F3) | gleiches Kamerabild im Inneren des beleuchteten Bereichs, gleiche Leistung; Streifen des Gitters sichtbar | 1 % (ohne den Randpixel: Träger des Felds), 8 % (der Rand; 2,6 % macOS, 5,5 % Linux) | ADR Gitter/Stapel | ✅ | `test_grating_field.py` |
| GF3 | Phasen der Ordnungen (Stufe F2): Gauß-Strahl senkrecht auf ein dielektrisches Lamellengitter (Λ = 10 µm), Ordnungen −1, 0, 1 | ihre Summe auf den Stützstellen in der Strahlmitte, je einfallendem E_x, gleich der Überlagerung Σ E_n·e^(inKx) einer ebenen Welle | 3e−3 (Winkelbreite des Strahls); ein Fehler im Phasenbezug gäbe O(1) | ADR Gitter/Stapel, Nachtrag 2 | ✅ | `test_grating_field.py` |
| GF4 | `fg.grating` mit Konfiguration: derselbe Strahl als Strahlen (Tabelle um die Strahlen gebaut) und als Feld, reflektiert und transmittiert | gleiche Leistung je Ordnung | 1e−4 | ADR Gitter/Stapel | ✅ | `test_grating_field.py` |
| GF6 | der Feldpfad des Gitters über eine Prozessgrenze (Port-Daten, wie im FourierGrating-Plugin) | jede Ordnung gleich wie im Prozess der Engine | 1e−12 | ADR Gitter/Stapel | ✅ | `test_grating_field.py` |
| GF-I | interpolierter Übertrag gegen den exakten; Fall nahe einer Rayleigh-Anomalie (Ordnung +1 streifend) | gleiche Felder; Rückfall auf den exakten Weg | Toleranz der Prüfung (1e−6 von \|T\|) | ADR Gitter/Stapel, Nachtrag 1 | ✅ | `test_grating_field.py` |
| GF6-ST | das Feld des Stapels über eine Prozessgrenze (Port-Daten, wie im FourierGrating-Plugin) | gleich wie im Prozess der Engine | 1e−12 | ADR Gitter/Stapel | ✅ | `test_stack_fields.py` |
| IS69b | Blende, die die Pupille auf 0,7 ihres Radius beschneidet (Eintrittspupille 2 mm, ideale Linse, Transport H), auf der Achse und bei 1°, 6 und 12 Ringe | Leistung der Felder = 0,7² der unbeschnittenen, gleich für beide Ringzahlen | 1 % (Polygon durch die Kantenpunkte) | #69 | ✅ | `test_clipped_field_support.py` |
| IS69 | Feldpunkte 0°, 0,5°, 1° durch eine ideale Linse (f = 10 mm, NA 0,1, Eintrittspupille, Startstrahlen des Backends) mit Transport H auf die Kamera; Strahlen direkt hinter der Quelle | Licht um f·tan θ wie auf der Achse (Anteil in zwei Airy-Radien), Leistung wie auf der Achse; ψ passt zu den Strahlrichtungen | 0,03; 1e−3; 1e−6 rad | #69 | ✅ | `test_tilted_field_h.py` |
| ST0 | Schichtstapel ohne Schichten (ADR Gitter als Feldoperator, F4): Luft/Glas, s und p, 0–80° | Fresnel (Transfermatrix); volles Feld je Strahl wie `optics.interface` | 1e−11 (streifend), Feld 1e−12 | ADR Gitter/Stapel | ✅ | `test_stack.py` |
| ST1 | λ/4-Antireflexschicht n = √n_s bei der Auslegungswellenlänge | R = 0, T = 1 | 1e−12 | Macleod | ✅ | `test_stack.py` |
| ST2 | Bragg-Spiegel (HL)⁵H über λ und Winkel, s und p; asymmetrischer Stapel mit absorbierender Schicht von vorn und von hinten; Totalreflexion von der Glasseite | Transfermatrix nach Macleod (eigener Code im Test), gegengeprüft mit der Airy-Rekursion; R + T = 1 ohne Absorption | 1e−10 | Macleod | ✅ | `test_stack.py` |
| W76 | H → S (R30a, `graph.spectrum`): Gauß-Strahl (w₀ = 5 µm, λ = 0,6 µm) 100 und 1000 z_R hinter der Taille (PFT), an der Taille (FFT, flache Phase); Gitterfeld von Fieldtracing (G → S über `ports.to_plane_waves`); Taille 0,2 µm (evaneszenter Anteil, `exec.spectrum_cut`) | Winkelspektrum Ẽ(κ) = w₀²/(4π)·exp(−κ²w₀²/4)·exp(−iκ²z/(2k)); Fehler der stationären Phase beim Gauß-Strahl z_R/z (Vorfaktor 1/(1 + i z_R/z) gegen das Gauß-Integral mit komplexer Breite); Leistung π w₀²/2; Anteil des analytischen Spektrums jenseits von k auf den Frequenzen des Gitters (kontinuierlich exp(−k²w₀²/2) = 0,11) | PFT: Fehler = z_R/z auf 2 % (gemessen 1,000·z_R/z); FFT 1e−4 (gemessen 2,2e−5); Gitter 1e−12; Leistung 1e−3 (gemessen ≤ 6e−5); Anteil 1 % | R30a | ✅ | `test_spectrum_links.py` |
| W77 | Rundreisen (R30a): S → H → S und H → S → H (PFT und FFT); R → S → R an den Strahlen einer aplanatischen Linse (NA 0,8); Verbindung mit S in einen Detektor und in eine dünne Linse; `fusion.convert` mit `to = S` (Standard jetzt H); schmales Bündel (2 µm) als Strahlen; Planer mit {R, H, S} | Definition: gleich dem Eingang, gleich R → H → R bzw. dem Bild und den Strahlen mit H; Leistung des Spektrums = Strahlleistung = Quelle; `exec.spectrum_rays`; „auto“ wie bisher (Linnik, Fokus), S nur zwischen Blöcken, die S nativ nehmen | PFT 1e−12 (gemessen 1e−15); FFT 1e−4 bzw. 1e−3 (gemessen 1,7e−5 bzw. 2,8e−4); Strahlen 1e−12 (gemessen 3e−15); Bild 1e−9 (gemessen 5e−14; seit R30b nimmt der Detektor S selbst: 1e−3 gegen H, gemessen 7,8e−4, W79); Leistung 1e−3 (gemessen 2e−16 gegen die Strahlen); Pläne exakt | R30a | ✅ | `test_spectrum_links.py`, `test_convert_block.py` |
| W78 | Fokus über S (R30a): Spektrum der Strahlen einer aplanatischen Linse (NA 0,8, R → H → S), Feld im Fokus als Summe der ebenen Wellen; W13 (NA 0,5) mit S auf der Verbindung in den Detektor | Richards–Wolf (`couplings.focus`, Gauß–Legendre, ohne Strahlen) wie W29; Fieldtracing `focus.richards_wolf` (Bessel-Integrale) wie W13 | \|Faktor\| 1e−3 (gemessen 6e−5), Phase +i 1e−6, Feld 2e−3 nach Leistungsnormierung (gemessen 9,3e−4); Spitze 2e−3 (gemessen 8,9e−4), Bild 5e−3 der Spitze (gemessen 1,2e−3) | R30a | ✅ | `test_spectrum_links.py` |
| W79 | Detektor mit S (R30b, `spectrum.spectrum_image`): zwei ebene Wellen bei ±θ (θ = 10 mrad, Amplituden 1 und 0,5, Phase 0,7, y-polarisiert) auf einem senkrechten und einem um 0,3 rad gekippten Detektor; zwei Wellen verschiedener Kohärenzgruppen; Gauß-Strahl (w = 0,5 mm) und Hutprofil durch eine aplanatische Linse (NA 0,5, 40 bzw. 30 Ringe) mit S auf der Verbindung in den Fokus; 0,5 mm hinter dem Fokus (Summe würde falten); H und S auf einem Eingang; Paraboloid von W17 mit S (ganze Pfade und knotenweise) | Streifen I = a₁² + a₂² + 2a₁a₂ cos(2k sin θ·x − φ) (Periode λ/(2 sin θ), Kontrast 2a₁a₂/(a₁² + a₂²), Phase φ); Intensitäten addieren; Richards–Wolf mit Gauß-Apodisation (Bessel-Integrale, im Test ausgeschrieben) bzw. Fieldtracing `focus.richards_wolf`; Bild mit H auf derselben Verbindung; Airy-Muster [2J₁(v)/v]² mit Spitze P·π NA²/λ² | Streifen 1e−10 (gemessen 2,5e−12), Kontrast und Phase aus der Ausgleichsrechnung 1e−9; Gauß-Fokus S gegen H 1e−3 (gemessen 7,5e−4), gegen Richards–Wolf 2e−4 (gemessen 6,8e−5; H: 7,8e−4); Hutprofil gegen Richards–Wolf 1e−3 (gemessen 4e−4); hinter dem Fokus über H wie H 1e−9 (gemessen 3e−15); Paraboloid gegen Airy 1e−3 (gemessen 5,6e−4), Spitze 1e−2 (gemessen 3,7e−4), knotenweise = ganze Pfade 1e−9 (gemessen 3e−16) | R30b | ✅ | `test_spectrum_detector.py` |
| W80 | Freie Ausbreitung im Spektrum (R30b, `spectrum.propagate`, Plan S4): Gauß-Strahl (w₀ = 20 µm, Gitter 32 w₀) um 0,5, 1 und 2 z_R verschoben; Gauß-Strahl der optischen Quelle (w₀ = 50 µm) mit S in einen Detektor bei z_R und 2 z_R (W14); PFT-Spektrum 100 z_R hinter der Taille um 50 z_R verschoben und mit der inversen PFT zurück; Fokus-Spektrum auf eine gedrehte, eine entgegengesetzt orientierte und eine um 0,2 rad gekippte Ebene; Kippung um 70° (Wellen, die die Ebene nicht vorwärts kreuzen); evaneszente Welle (k∥ = 1,2 k) | Fresnel-Integral der Gauß-Funktion = paraxialer Gauß-Strahl mit e^(ikz) und Gouy-Phase (nichtparaxial 1/(k w₀)² ≈ 2e−5); W14-Profil (w₀/w)² exp(−2ρ²/w²); geometrische Ausbreitung von Fieldtracing (`GridlessField.propagate`); dasselbe Feld an denselben Punkten im Raum, Leistung erhalten; Anteil der Leistung der Wellen mit k·n ≤ 0; exp(−κΔz), κ = sqrt(k∥² − k²) | Gauß 1e−4 (gemessen 1,6e−5); Detektor 1e−2 (gemessen 3,8e−3 bei z_R, H 7,8e−3; bei 2 z_R über H), Leistung 1e−3 (gemessen 3e−5); PFT: Orte 1e−12, Phase 1e−8, Amplitude 1e−10 (gemessen 4e−16, 4e−11, 6e−12); Feld im Raum 1e−10 (gemessen 6,6e−13), Leistung 1e−12; Anteil 1 %; Abklingen 1e−12 | R30b | ✅ | `test_spectrum_detector.py` |
| W81 | Zwei Gitter in Folge mit S (R30c, `fg.grating`): (a) ebene Welle (diskret, 3° bei 25° Azimut, gemischte Polarisation) durch zwei Lamellengitter (Λ = 1 µm, Glas, Δn = 0,03 bzw. 0,01) mit 2 µm Abstand; (b) Gauß-Strahl (w₀ = 35 µm, 5°) durch zwei Phasengitter (Λ = 10 µm, Ordnungen −1, 0, 1), Gitter 2 in der Ebene von Gitter 1 bzw. 20 µm dahinter, interpolierte Übertragung | (a) FourierGrating mit beiden Gittern und dem Abstandshalter in einer Struktur (Mehrfachreflexionen zwischen den Gittern fehlen der Kette, ∝ Δn²); (b) H-Kette derselben Blöcke (Feldoperator F1) auf ihren Stützstellen, mit Abstand: die Beugung z/z_R, die der geometrische Schritt der H-Kette auslässt | (a) 1e−4 bzw. 1,5e−5 (gemessen 5,9e−5 bzw. 5,7e−6, Verhältnis 10 ≈ (Δn)²); (b) ohne Abstand 1e−3 (gemessen 5,8e−4, Abtastung der H-Kette: 1,8e−3 mit 6 statt 10 Ringen), mit Abstand Abweichung/(z/z_R) in [0,5; 1,5] (gemessen 2,7e−3 gegen 2,9e−3) | R30c | ✅ (ohne FourierGrating übersprungen) | `test_spectrum_blocks.py` |
| W82 | Energie mit S (R30c): kontinuierliches Spektrum (121 Wellen, Taille ≈ 20 µm, 10° und 4° außer der Einfallsebene) auf das Lamellengitter von GF1, reflektierte und transmittierte Ordnungen; dasselbe Spektrum auf einen Bragg-Spiegel (`fg.stack`) | verlustfrei: Σ R_n + Σ T_n = 1 bzw. R + T = 1 (Leistung je Welle k_z\|E\|²/Δ²k, Δ²k erhalten) | 1e−10 bzw. 1e−12 (gemessen 4e−15 bzw. 7e−16) | R30c | ✅ (ohne FourierGrating übersprungen) | `test_spectrum_blocks.py` |
| W83 | Stapel und verdichtete Gruppe mit S (R30c): Schicht n = 2,0, 0,3 µm zwischen Luft und Glas, diskrete Wellen bis 50° in beliebigem Azimut und ein kontinuierliches Spektrum, von vorn und von hinten (Totalreflexion aus dem Glas); verdichtete Platte von R29 (n = 1,5, drei innere Zweige), Wellen auf den Gitterpunkten der Tabelle | Airy-Formel einer Schicht (Fresnel-Koeffizienten, p̂ = ŝ × k̂) je Welle, komplex r_s, t_s, r_p, t_p; dΩ dahinter = Δ²k/(k k_z); Platte: t₀₁t₁₂e^(iβ)·Σ_{m≤2}(r₁₀r₁₂e^(2iβ))^m | Stapel 1e−11 (gemessen 1,9e−13), dΩ 1e−12; Platte 1e−9 (gemessen 2e−12) | R30c | ✅ (ohne FourierGrating übersprungen) | `test_spectrum_blocks.py` |
| W84 | Teilchen mit S am Eingang (R30d, `fusion.particle`): W29–W31 mit S-Verbindung. (a) Spektrum, das CliffordBem von einer S-Verbindung bekommt (Strahlen einer aplanatischen Linse, NA 0,8, R → H → S an der Linse, im Spektrum auf den Port des Teilchens verschoben); diskrete Welle (0,3 rad, versetzt) auf den Port; Spektrum in anderem Medium; (b) ebene Welle als diskretes Spektrum auf die Kugel (R = 0,25 µm, n = 1,5), Netzstufen 6 und 8 | (a) Richards–Wolf (`couplings.focus`, Gauß–Legendre, ohne Strahlen) wie W29; der Debye-Weg je Strahl (W29); Phase e^(ik·(P − o)) der ebenen Welle; Ablehnung `exec.particle`; (b) Mie (`tests/mie_reference.py`) mit Richardson über zwei Netze wie W31; der Strahlweg von W31 (dieselbe ebene Welle), Leistung der Strahlen mit ihrer Fernfeld-Quadratur | (a) \|Faktor\| 1e−3 (gemessen 6,5e−5), Phase +i 1e−6 (gemessen 4e−12), Feld 2e−3 (gemessen 9,3e−4); = Debye-Weg 1e−9 (gemessen 5e−13); Leistung = Strahlen 1e−3 (gemessen 0); Port-Phase 1e−12 (gemessen 0); (b) feines Netz 5e−2 (gemessen 3,6e−2), konvergierend, extrapoliert 5e−3 (gemessen 3,3e−3; Strahlweg mit Delaunay-Flächen 7e−3); = Strahlweg 1e−9 (gemessen 5e−15) | R30d | ✅ (b ohne CliffordBem übersprungen) | `test_particle_spectra.py` |
| W85 | K3 ohne Strahlen zwischen Fokus und Teilchen (R30d): (a) Fernfeld eines Dipols (p = (1; 0,3i; 0), analytisch) wie es das Teilchen abgibt (Port 2 µm vor dem Mittelpunkt, `particle.scattered_spectrum`), S → H auf einer Ebene 0,1 bzw. 1 mm davor; S → H → R (lineares p); Port-Daten; (b) Pilot K3 im Graphen mit S auf beiden Verbindungen: Quelle → Linse (NA 0,8) → [S] → Teilchen (R = 0,25 µm, n = 1,5, Netzstufe 4) → [auto, bleibt S] → Detektor 1 mm vor dem Teilchen | (a) Kugelwelle E∞ e^(ikr)/r der Fernfeld-Entwicklung (stationäre Phase ist für sie exakt); exaktes Dipolfeld (Nahfeldterm, relativ 1/(kD)); Leistung (4π/3) k⁴ \|p\|²; Richtung jeder Stützstelle = Richtung ihrer Welle; Strahlen laufen vom Mittelpunkt aus, Leistung je Richtung; (b) CliffordBem allein (`BeamField.focused`, Fernfeld, ohne Adapter) wie W30: Anteil in der NA und \|E∞\|²/r² je Einfallsleistung auf den Pixeln; der Strahlweg von W30 | (a) Kugelwelle 1e−9 (gemessen 3,4e−12); Abweichung vom Dipolfeld / (1/(kD)) = 1 ± 2 % (gemessen 0,9991); Leistung 1e−12 (gemessen 2e−16); Richtungen 1e−9 (gemessen 3e−16); Strahlen durch den Mittelpunkt 1e−9 (gemessen 2e−13), Leistung in der NA 1e−2 (gemessen 3,9e−3, Delaunay-Flächen); Port-Daten bitgleich; (b) Anteil 5e−3 (gemessen 4,3e−4, Anteil 3,92 %); gegen den Strahlweg 5e−3 (gemessen 1,8e−3); Bild 1e−2 der Spitze (gemessen 5,5e−3) | R30d | ✅ (b ohne CliffordBem übersprungen) | `test_particle_spectra.py` |
| W86 | Elliptische Rückstreuung auf einem gekippten Detektor (R31, Fall aus R30d): (a) Fernfeld eines Dipols mit p = (1; 0,3i; 0) als Spektrum des Teilchens, S → H 1 mm davor, Detektor (±0,4 mm, 15²) ungekippt und um 1,5 mrad gekippt (H → R → H in `field._onto`); (b) K3 mit S (W85 b) auf einem um 1,5 mrad gekippten Detektor 1 mm vor der Kugel | (a) Kugelwelle \|E∞\|²/r² auf den Pixeln; (b) \|E∞\|²/r² von CliffordBem allein und das Bild des ungekippten Detektors | (a) 1e−2 der Spitze, Pixel ≥ 0,99 des Sollwerts (gemessen 3,9e−3 ungekippt, 5,0e−3 gekippt; vor R31 gekippt 8,7e−2, Pixel bis 0,906); (b) 1e−2 der Spitze, Pixel ≥ 0,98 (gemessen 4,4e−3, gegen ungekippt 7,8e−3, Pixel ≥ 0,995; vor R31 7,0e−2, Pixel bis 0,867) | R31 | ✅ (b ohne CliffordBem übersprungen) | `test_complex_polarisation.py`, `test_particle_spectra.py` |
| W87 | Fresnel-Rhombus (R31): Glas n = 1,51, zwei `optics.interface` mit parallelen Flächen, Totalreflexion bei 54,6°, Licht linear unter 45° zur Einfallsebene; eine Reflexion allein | Randbedingungen der Maxwell-Gleichungen direkt gelöst (tangentiales E und H stetig, E ⟂ k, evaneszente transmittierte Welle), nicht die Fresnel-Formeln des Codes; Born/Wolf 1.5.4: δ = 45,0° je Reflexion, \|S3\|/S0 = \|sin 2δ\| | Feld je Strahl 1e−12 (gemessen 5e−16; vor R31: 0,78, Leistung 2 %), verlustfrei 1e−12, zirkular 1e−12; als Feld (R → H) dieselben Stokes-Parameter | R31 | ✅ | `test_complex_polarisation.py` |
| W88 | Rundreise H → R → H eines elliptisch polarisierten Gauß-Strahls (R31): `optics.collimated_source` mit komplexer `polarisation` (Elliptizität χ = 0,35, Lage ψ = 0,6), w = 0,1 mm, 20 Ringe; R → H auf einer Ebene, H → R → H auf derselben | Definition: dieselben Stokes-Parameter je Stützstelle und integriert, S3/S0 = sin 2χ, S2/S1 = tan 2ψ; Leistung | 1e−12 (vor R31: S3 → 0, Leistung 0,876) | R31 | ✅ | `test_complex_polarisation.py` |
| W89 | Lineare Polarisation und ältere Daten (R31): `split_field` für lineare Felder beliebiger Phase (auch zwei gleich große Komponenten), `physical_split` für s- und p-Licht; `RayBundle` mit reellem `prt`/`jones` über Port-Daten; bestehende Tests mit deterministischen Ergebnissen | Aufteilung von R18–R30 (im Test ausgeschrieben), Faktor und mitgeführte Polarisation von R27; dieselben Felder; Ergebnisse vor R31 | 1e−15 bzw. 1e−14; complex128, bitgleich; 1e−12 (gemessen an 236 Tests: linear polarisierte Strahlen ≤ 2,7e−11, Bilder linearer Fälle ≤ 1,3e−15; Abweichungen nur mit elliptischem Licht) | R31 | ✅ | `test_complex_polarisation.py` |
| W99 | Gitter-Block mit hp-FEM (R35, `hpfem.grating`), ebene Grenzfläche Luft/Glas n = 1,5 als hp-FEM-Job (Zelle des Beispiels des hp-FEM-Plugins ohne Steg, strukturiertes Netz, Ordnung 3), λ = 0,5 µm, Einfall 30°, TE und TM | Fresnel: reflektierte Ordnung 0 = abs(r_s)², abs(r_p)², transmittierte = 1 − abs(r)², andere Ordnungen leer (analytisch, Born/Wolf 1.5.2) | 1e−6 (gemessen 3,5e−12) | R35 | ✅ (ohne hp-FEM übersprungen) | `test_hpfem_grating.py` |
| W100 | Dasselbe mit Steg n = 1,5 (200 × 148 nm, Λ = 0,4 µm), Einfall 20°, s und p, beide Seiten | jede Ordnung = Effizienz von hp-FEMs `grating.solve` an derselben Zelle (ohne Adapter, Tabelle und PRT-Kette); verlustfrei Σ R_m + Σ T_m = 1 | 1e−6 (gemessen 3e−8); 1e−3 (gemessen 7e−5, Bilanz des FEM-Netzes) | R35 | ✅ (ohne hp-FEM übersprungen) | `test_hpfem_grating.py` |
| W101 | Tabelle des Blocks um ein Bündel σ_x = 0,04 … 0,08 (Schritt 0,02, Rand 0,01: 4 × 4 Knoten, Ordnung 2), fern der Rayleigh-Anomalien bei σ = ±0,25; Bündel breiter als `max_nodes` | Interpolation bei σ = (0,065; 0,003) = direkte Jones-Matrix (`direct_jones`); zweite Anfrage aus dem Operator-Speicher; zu breites Bündel: `exec.param` vor dem ersten Löserlauf | 2e−4 rel. | R35 | ✅ (ohne hp-FEM übersprungen) | `test_hpfem_grating.py` |
| W102 | Gewichte der Kohärenzgruppen (#155): Blende r = 1 mm → Detektor, zwei Wellenlängen, zwei Feldpunkte, Bestrahlungsstärke 1 W/mm² je Gruppe; Gewichte (1; 1), λ (1; 0,1), Feld (1; 0,25), gemischt (0,5; 2) × (0,3; 1); Gewicht 0 | Leistung π r² Σ w_λ·w_Feld (analytisch); Gewicht 0: kein Strahlstart der Gruppe | 5e−3 rel. (gemessen +0,09 … +0,3 %) | #155 | ✅ | `test_source_weights.py` |
| W103 | Michelson aus Raytatouilles Referenzen (ideale Elemente, nicht gekippt), zwei Wellenlängen 0,6328 / 0,5 µm mit Gewichten (1; 0,25), Testspiegel um Δ verschoben, ganze Pfade und knotenweise | I(Δ)/I(0) = Σ w_i (1 + cos(4πΔ/λ_i)) / (2 Σ w_i) bei vier Δ | 2e−3 abs. | #155 | ✅ | `test_source_weights.py` |
| W104 | Rückwärtskompatibilität (#155): Gewichte 1 oder nicht angegeben | dasselbe Bild bitgleich (Faktor 1 wird nicht angewandt) | exakt | #155 | ✅ | `test_source_weights.py` |
| W105 | Höhenkarte (Lücke V2): `display.height_map` einer Karte mit NaN | Werte × 1e6 (mm → nm) auf demselben Raster, NaN bleiben, Einheit nm | exakt | KLI-0 | ✅ | `test_height_map.py` |
| W106 | Höhenkarte über Port-Daten; Statistik einer bekannten Karte | bitgleich (NaN eingeschlossen); Mittelwert, RMS, Spitze-Tal nach Definition | exakt; 1e−12 | KLI-0 | ✅ | `test_height_map.py` |
| W107 | Ansichten anderer Blöcke: Bild mit Einheit in `display.image`, Kurven in `display.plot` | Einheit, Achsen und Kurven unverändert; Kamerabild wie bisher W/mm² | exakt | KLI-0 | ✅ | `test_height_map.py` |
| W108 | Sweep um einen Sweep (Toleranz um einen Scan, KLI-U): analytischer Michelson, innerer Scan von Spiegel B, äußerer Sweep verlängert Arm A um zwei innere Schritte | innere Kurve um genau zwei Stellungen verschoben; äußeres Maß = Mittel der inneren | 1e−9 rel.; 1e−12 | KLI-U | ✅ | `test_meta.py` |
| W109 | Zweite Quelle (#176, `add_raytatouille`): Kamerasystem (Blende r = 1 mm, 0,55 µm) und Heizsystem (r = 0,5 mm, 0,808 µm), beide mit den Flächen STO/IMG und den Elementen stop/img, zwei Feldpunkte; ganze Pfade und knotenweise; Importreihenfolge getauscht | jeder Detektor = Bild seines Systems allein (Modell nur aus diesem System); Leistung π je Feldpunkt | 1e−12 der Spitze (gemessen bitgleich); 2e−2 | #176 | ✅ | `test_second_source.py` |
| W110 | Bewegung bleibt in ihrem System (#176): `offset`, `pose_offset`, `drive` am Heizdetektor (Flächen-Id, Ort im Baum und Normale wie beim Kameradetektor) | Kamerabild = Kamerasystem allein unbewegt; Heizbild = Heizsystem allein mit derselben Bewegung | 1e−12 (gemessen bitgleich; ohne die Trennung schlagen alle sechs Fälle fehl) | #176 | ✅ | `test_second_source.py` |
| W111 | Licht zweier Quellen inkohärent (#176): derselbe Strahl (0,55 µm) aus zwei Systemen, Bündel hinter den Blenden auf einer Ebene | Schlüssel `source` bzw. `heat_source`; Summe der Intensitäten = 2 × ein Strahl (unter einem Schlüssel wären es 4 ×) | 1e−9 rel. | #176 | ✅ | `test_second_source.py` |
| W112 | Heizbild aus dem Strahlengang (#176): Gauß-Strahl (Amplitude e^(−ρ²/w²), w = 0,5, Pupille a = 0,1 mm) auf einen Detektor in der Probenebene; das Bild als `heating` von `hpfem.thermoelastic` (A = 0,65) | Leistung π w²/2 (1 − e^(−2/w²)), Spitze 1/a², 1/e²-Radius w·a (Gauß, analytisch); absorbiert A · Bildleistung, Höhe und Temperatur wie der Gauß-Fleck des Blocks aus `spot_power`/`spot_radius` | 5e−3 (gemessen 1,3e−3); 2e−2 (gemessen: absorbiert 1,2e−2 gegen A·P, Mitte 5,2e−3, Temperatur 5,1e−3 – hp-FEM 0.7 und Raytatouille in zwei Umgebungen) | #176 | ✅ (Kette ohne hp-FEM 0.7 übersprungen) | `test_second_source.py` |
| W113 | Gitter im zweiten System (#176): Linnik-Arm als Heizsystem, Probe durch `fg.grating` mit Spiegeltabelle ersetzt (W22) | Bild des Linnik allein mit Spiegel; Kamerabild unverändert; `rtt_source` bleibt am Ersatzblock | 1e−9 der Spitze | #176 | ✅ | `test_second_source.py` |
| W75 | Daten im Workflow statt Dateien (CAD ADR 0010, W4; Befund: ein `.rttf` mit Gitterprobe rechnete auf einem anderen Rechner nicht, „cannot read …“): `fg.grating` mit eingebetteter Jones-Tabelle (`table_data`) bzw. FourierGrating-Konfiguration (`config`), `fg.stack` mit `config`; Einbetten in Modell, Gruppenvariante und Socket-Graph | Ordnungen (Richtung, Amplitude, OPL, PRT) wie mit der Datei (W19/W26), Stapel wie mit der Datei und Fresnel (ST0); Pfad danach leer, Dokument ohne Pfad rechnet nach Löschen der Datei; unlesbare Datei `graph.file_unreadable`, relative CAD-Datei absolut und `graph.file_external`; ohne Datei und Kopie `exec.param` mit Hinweis auf „Check workflow“ | exakt (Stapel gegen Fresnel 1e−11) | ADR 0010 | ✅ | `test_embedded.py` |
| W74 | Meta-Block über Blöcke eines anderen Prozesses (#70): `meta.sweep` über den Referenzspiegel des Michelson, per Antrieb und per Pose (`pose_offset[2]`), die `rtt.*`-Blöcke hinter einem Lieferanten; Lieferant mit einem vorbereiteten Lauf, Parameter 40 → 20 → 40 | wie im Prozess der Engine (cos²); der Lieferant sieht 40, 20, 40 | 1e−12 | ADR 0010 D6 | ✅ | `test_remote_blocks.py` |
| W73 | Linnik mit Phasengitter als Probe (CAD ADR 0010, W4): der Block `fg.grating` bei einem Lieferanten hinter einem JSON-Kanal, wie im FourierGrating-Plugin von Raytatouille Fusion | Kamerabild wie mit dem Gitter im Prozess der Engine | 1e−12 | ADR 0010 | ✅ | `test_grating_rtt.py` |
| W72 | Umbenannter Gitterblock (CAD ADR 0010, W4): ein Graph, ein Modell und die Varianten einer Gruppe mit `fusion.grating` laden | als `fg.grating`, gespeichert mit der neuen Kennung; die Bibliothek kennt nur `fg.grating` | exakt | ADR 0010 | ✅ | `test_grating.py` |
| W71 | Raytatouille-Blöcke in einem anderen Prozess (CAD ADR 0010 D6, W3): alle `rtt.*`-Blöcke des Linnik bei einem Lieferanten hinter einem JSON-Kanal, knotenweise und ganze Pfade; der Lauf einmal vorbereitet (Graph mit den Systemdaten und Ästen) | Kamerabild wie im Prozess der Engine; ein `prepare` je Lauf; Zeiten gemessen (Beispiel: knotenweise 23 → 74 ms, ganze Pfade 5 → 9 ms bei 9 Anfragen) | 1e−12 | ADR 0010 | ✅ | `test_remote_blocks.py` |
| W9 | Michelson aus Raytatouilles Referenzen über Import, Graph und Raytatouille-Backend, Testspiegel um 1 mrad gekippt | λ/sin 2θ; eine Kohärenzgruppe für beide Arme | Abstand < 1e−2 rel. (Strahlraster), Kontrast > 0,99 | R15 | ✅ (ohne Raytatouille übersprungen) | `test_execute.py` |

| PS1 | Phasenraum-Übergang Feld → Pakete (Husimi): Leistung, zweite Momente (Wigner + Fenster), Stokes, Kopplung in eine Gauß-Mode | analytische Gauß-Integrale | Leistung 1e−12, Momente ≤ 0,5 %, Kopplung 2 % | S9b-1 (Scattuccino D8/D10) | ✅ | `test_phasespace.py` |
| PS2 | Fokussierter Strahl: Pakete geradlinig weitergeführt gegen Wellenausbreitung (Winkelspektrum) | Wellenmoment + Fensterverbreiterung | < 2 % (gemessen ≤ 0,8 %) | S9b-1 | ✅ | `test_phasespace.py` |

## F1–F5: FourierGrating-Adapter (R1)

FourierGrating 0.16.0 (Commit `959c93b`), RCWA, CPU-Kern; seit 2026-11-12 eingestellt auf 0.18.0
(Commit `174ef93`, baut auch mit Apple clang), seit 2026-11-13 auf `b3e2c31` (S-Matrix in der
s/p-Basis, FG #4), Tests F1–F5, K1, J1–J5, W26/W27 unverändert grün. Alle Vergleiche über die
Adapter-Schnittstelle in den Konventionen von Raytatouille.

**Befund zur Basis bei senkrechtem Einfall:** FourierGrating nimmt für die Ordnungen bei κ = 0
s = (0, 0, 1), für die Einfallswelle aber s_ein = (sin ψ, 0, −cos ψ). Bei φ = 0, ψ = 0 haben
dadurch amp_s und amp_p der Ordnungen das umgekehrte Vorzeichen gegenüber Convention A
(gemessen: r = +0,2 statt r_s = −0,2 an Luft/Glas). Physikalisch ist das richtig – es ist nur
eine andere Basis –, aber wer amp_s direkt als r_s liest, liegt bei senkrechtem Einfall falsch.
Der Adapter rekonstruiert deshalb die kartesischen Felder mit FourierGratings eigener Basis und
gibt nur diese weiter; F1 prüft gerade den senkrechten Einfall.

**Querprobe (F5):** Derselbe Schichtstapel (2,1 über 1,45 auf Glas, Dicken Vielfache von
λ/40) mit dem BWPM-Adapter (Gitter 80², 60 Iterationen) und dem FourierGrating-Adapter: Reflexion
und Transmission stimmen untereinander und mit der Transfer-Matrix auf < 10⁻⁹ überein (Transmission
nach Verschiebung um eine Scheibe, weil der hintere Port der BWPM eine Scheibe hinter der letzten
Grenzfläche liegt). Damit ist die offene Querprobe aus BWPM K16 erledigt.

## K1: Pilot Gitter im Raytracer (R3)

Raytatouille 0.9.0 (Commit `708b6dd`), FourierGrating 0.16.0. Effizienzen je Ordnung (Leistungsanteil,
Transmission und Reflexion) des Lamellengitters:

| Einfall | Pol. | T(−1) | T(0) | T(+1) | R(−1) | R(0) | R(+1) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0° | s | 0,3162 | 0,0768 | 0,3162 | 0,0323 | 0,2263 | 0,0323 |
| 0° | p | 0,3677 | 0,1307 | 0,3677 | 0,0518 | 0,0302 | 0,0518 |
| 4,6° | s | 0,2942 | 0,0762 | 0,3074 | 0,0143 | 0,2592 | 0,0486 |
| 4,6° | p | 0,4107 | 0,1349 | 0,3183 | 0,0481 | 0,0207 | 0,0672 |

Ergebnisse: Raytatouille lenkt Ordnung m in dieselbe Richtung wie FourierGrating die Ordnung n = m
(gleiches Vorzeichen bei Gittervektor = lokale x-Achse); die Pfadtransmission jeder Ordnung ist
genau die eingetragene Effizienz (keine doppelte Zählung von Grenzflächenverlusten, weil das Gitter
zwischen gleichen Medien liegt); die Energie über alle Ordnungen ist erhalten.

**Befunde für den Fusion-ADR (R5):**

1. `diffraction_efficiency` ist in Raytatouille eine Zahl je Ordnung und Fläche, unabhängig von
   Wellenlänge, Einfallswinkel und Polarisation (ADR 0025, Punkt 5). Schon bei 4,6° Einfall
   ändern sich die Effizienzen um bis zu 12 % (p, −1: 0,368 → 0,411), und s und p unterscheiden
   sich um bis zu 70 % (0. Ordnung). Für eine echte Kopplung braucht Raytatouille eine
   **Tabelle über (λ, Einfallsrichtung)** mit **Jones-Matrix je Ordnung** statt einer Zahl;
   der Pilot behilft sich mit einem System je Wellenlänge, Einfall und Polarisation.
2. Die Effizienz wirkt nach der eigenen Interaktion der Fläche (Fresnel der Ordnung 0). Liegt ein
   rigoros gerechnetes Gitter auf einer Grenzfläche zwischen verschiedenen Medien, muss die
   Kopplung durch diesen Faktor teilen – oder die Fläche bekommt eine ideale Interaktion.
3. Reflektierte Ordnungen eines Transmissionsgitters (hier bis 26 %) sind in einem sequenziellen
   Pfad nur über einen zweiten Pfad mit `reflect` erreichbar; die Tabelle muss beide Seiten
   liefern (der Adapter tut es).

## C1–C3, K3: CliffordBem und Teilchen im Fokus (R4)

CliffordBem 0.63 (Commit `41e64e6`), Kugel aus 720 flachen Dreiecken, R = 0,25 µm, n = 1,5 in
Vakuum, λ = 0,6 µm.

- **C1:** Eine ebene Welle über den Adapter (Phase 1 am vorderen Port, 2 µm vor dem Mittelpunkt)
  ergibt dieselbe Spur wie `solve_plane_wave` mal e^(ik·2 µm), auf 10⁻⁷.
- **C2:** σ_ext 3,0 % unter Mie, Fernfeld bei 0,3 und 1,0 rad 2,8 % – die bekannte Genauigkeit
  flacher Elemente bei dieser Auflösung (CliffordBem selbst: 1,1 % bei 2 000 Dreiecken).
  σ_sca aus den Port-Spektren gegen σ_ext 1,4 %.
- **C3:** Verschiebung um (0,3; −0,1; 0,4) µm: Amplituden auf 10⁻⁵ wie vorhergesagt.
- **K3:** Das Richards-Wolf-Spektrum (`couplings.focus`) gleicht `BeamField.focused` auf 10⁻¹³
  nach Normierung (reeller Faktor: gleiche Phasenkonvention). Vom Strahl kehren **3,70 %** der
  Leistung in die NA 0,8 zurück, über Ports und Spektren wie direkt in CliffordBem (< 10⁻⁶);
  insgesamt streut die Kugel das 2,16-fache der Strahlleistung (möglich bis 4×, weil die
  Extinktion die Interferenz mit dem Strahl enthält).

**Befunde für den Fusion-ADR (R5):**

1. **Fernfeld → Port-Spektrum:** Die Weyl-Darstellung E_s = (ik/2π)∫E∞ e^(ik k̂·r) dΩ ist nur
   mit evaneszenten Anteilen exakt. Lässt man sie weg, fehlt in einer Port-Ebene in endlichem
   Abstand ein Beitrag, der nur wie 1/r abfällt (Randterm streifender Richtungen): gemessen 6 %
   auf der Achse in 2–6 µm Abstand. Für alles, was ein Objektiv mit NA < n erreicht, ist das
   Spektrum dagegen exakt. Ports zu Streukörpern sollten deshalb **Spektren** (S) sein, nicht
   Gitterfelder in einer nahen Ebene.
2. **Kontinuierliche Spektren brauchen Gewichte:** Ein auf Quadraturrichtungen diskretisiertes
   Spektrum (Strahl, Fernfeld) hat eine Leistung (2π)²/k Σ|A|²dΩ; die Port-Typen tragen dafür
   `solid_angle`. Diskrete Wellen (Gitterordnungen) und Spektren lassen sich nicht ohne diese
   Unterscheidung addieren.
3. **Numerische Transversalität:** Das Fernfeld flacher Elemente ist nur auf etwa 1 % transversal;
   die Rekonstruktion von E_z aus (E_x, E_y) verstärkt das nahe streifender Richtungen
   (σ_sca vorher 6 % zu groß). Der Adapter projiziert transversal.

## J1–J5: Tabellierte Beugungsinteraktion (R6)

Prototyp `rtt_fusion.couplings.jones_table` für den ADR-Entwurf
`docs/adr-entwurf-beugungstabelle.md`; Gitter aus K1.

**Konvergenz der Interpolation** (Messung außerhalb der Tests, 30 Zufallspunkte, λ 0,585–0,615 µm,
σ_x ±0,08, Tabellen λ × σ_x mit n × n Stützstellen, σ_y 4 Stützstellen; größter Fehler eines
Eintrags von J_m gegen FourierGrating direkt):

| n | Schritt σ_x | linear | kubisch |
| --- | --- | --- | --- |
| 5 | 0,05 | 9,0·10⁻³ | 2,5·10⁻³ |
| 9 | 0,025 | 1,6·10⁻³ | 2,5·10⁻⁴ |
| 17 | 0,0125 | 5,9·10⁻⁴ | 1,4·10⁻⁵ |

**Nahe der Rayleigh-Anomalie** (Ordnung ±1 streifend bei σ_x ≈ ±0,143, λ = 0,6 µm; Tabelle
σ_x 0,10–0,20): Zellen, die die Anomalie enthalten, haben Fehler 0,11 / 0,087 / 0,031 bei
Schritt 0,025 / 0,0125 / 0,0063 (≈ √h), Zellen daneben 5,9·10⁻⁴ / 1,4·10⁻⁴. Die Prüfung
`near_rayleigh_anomaly` (Vorzeichenwechsel von |σ + m′λ/Λ| − n über der Zelle, alle Ordnungen,
beide Medien) erkennt genau die schlechten Zellen.

## X1–X4: SpeckleBem (R8)

SpeckleBem 0.1.0 (Commit `4f04efe`), Kugel R = 0,25 µm aus `make_sphere` mit Kanten ≤ λ/10
(1 280 Dreiecke), ε = 2,25 + 0,3i (in SpeckleBem 2,25 − 0,3j), λ = 0,6 µm, dicht, GMRES 10⁻⁸.

| Größe | Adapter | Mie | Abweichung |
| --- | --- | --- | --- |
| σ_ext (µm²) | 0,5353 | 0,5402 | −0,9 % |
| σ_sca aus den Port-Spektren | 0,3716 | 0,3751 | −0,9 % |
| σ_abs = σ_ext − σ_sca | 0,1637 | 0,1650 | −0,8 % |

Querprobe gegen CliffordBem (720-Dreieck-Kugel aus `make_icosphere(8)`, 17,5° Einfall,
Polarisation (0,8; 0,2 + 0,4i)): Port-Spektren vorn 1,7 %, hinten 0,7 % (größte Abweichung
relativ zum Maximum), Leistungen 2,7 % bzw. 1,2 %. Die Unterschiede liegen im Bereich der
Diskretisierung beider Löser; ein Konventionsfehler (Konjugation, Einheiten, Phasenbezug) gäbe
Abweichungen der Größenordnung 1 (X2: Verstärkung statt Absorption).

**Befund für SpeckleBem (Vorschlag, dort nur lesend):** Der Bau scheitert mit pybind11 3.x
(`bind_excitation.cpp:151`: Lambda mit zwei verschiedenen `pybind11::typing::Tuple`-Rückgabetypen,
3er-Vektor und N×3-Matrix). Mit pybind11 < 3 baut es. Eine Beschränkung über `PIP_CONSTRAINT`
reicht in der CI nicht: Ein früher installiertes Modul bringt pybind11 3.x in die Umgebung, und
CMake findet es auch bei isoliertem Bau. Die CI installiert deshalb pybind11 < 3 und baut
SpeckleBem ohne Isolation (`.github/workflows/ci.yml`). Issue-Entwurf für SpeckleBem:
`docs/vorschlaege/specklebem-pybind11.md`.

## H1–H3: hp-FEM-Gitter und Querprobe mit FourierGrating (R9)

hp-FEM 0.4.0 (Commit `dce07d5`), `grating.jones` auf einer Einheitszelle aus `hpfem.meshing`
(gmsh, `element_sizes(p=2)`, Ordnung 5; 822 Zellen), Lamellengitter wie K1. Größte Abweichung
der komplexen Vektoramplituden gegen FourierGrating (Nx = 15, selbst auf 10⁻⁴ konvergiert),
relativ zum Betrag der Ordnung:

| Einfall | R(−1) | R(0) | R(+1) | T(−1) | T(0) | T(+1) |
| --- | --- | --- | --- | --- | --- | --- |
| 0° | 1,3 % | 0,21 % | 0,82 % | 0,10 % | 0,22 % | 0,21 % |
| 4,6° | 2,2 % | 0,23 % | 1,1 % | 0,45 % | 0,23 % | 0,45 % |
| 4,6°, φ = 40° | 2,0 % | 0,23 % | 0,96 % | 0,31 % | 0,15 % | 0,40 % |

Ordnung 6 statt 5 auf demselben Netz ändert nichts: Die Ecken der Lamelle begrenzen die
p-Konvergenz, verfeinert werden muss das Netz (h). Auf dem feinsten Netz (`p=1`, Ordnung 6,
2 426 Zellen) liegen die Effizienzen bei s und 0° auf 0,1–0,3 % an FourierGrating (R(±1) 0,03221
/ 0,03223 gegen 0,0323; R(0) 0,22611 gegen 0,2263; T(0) 0,07676 gegen 0,0768; T(±1) 0,3165 gegen
0,3162). Die Querprobe bestätigt beide Adapter mit allen Konventionsumrechnungen: Rahmen, s/p-
Vorzeichen (hp-FEM: ŝ = k̂ × ŷ, p̂ = ŝ × k̂), Leistungsnormierung, Bezug auf Zellrand und
Stapelgrenzen; ein Fehler darin gäbe Abweichungen der Größenordnung 1.

## K4: Biosensor mit Brechzahlprofil aus der Molekulardynamik (R10)

BioOptoMD braucht CUDA und lief hier nicht; der Adapter liest seine Ausgabeformate
(`analysis.export_refractive_index`, Tracker-Zeitreihen; Commit `4a4c492`), die Testprofile sind
synthetisch in diesem Format (2 Replicas, Δz = 0,05 nm, 400 Bins). Kretschmann-Anordnung,
p-Polarisation, Resonanz ohne Schicht bei 72,214°:

| Profil | ∫(n − n_w) dz | Verschiebung | 1-nm-Schichten statt 0,05 nm |
| --- | --- | --- | --- |
| exponentiell, 0,12·e^(−z/3 nm) | 0,3559 nm | 0,5403° | +1,4·10⁻⁴ |
| Kasten, 0,06 auf 6 nm | 0,3564 nm | 0,5407° | 0 |
| exponentiell, doppelte Amplitude | 0,7119 nm | 1,0581° | +4,7·10⁻⁴ |

Verschiebung je optischer Überschussdicke: 1,5182 bzw. 1,5172 °/nm – formunabhängig auf
0,07 % (de Feijter); bei doppelter Amplitude 1,958-fach (2 % nichtlinear). Die Vergröberung auf
1-nm-Schichten ändert die Verschiebung um < 5·10⁻⁴: Für Plasmonensensoren genügt ein grobes
Profil, die MD-Auflösung von 0,05 nm wird nicht gebraucht.

**Befund für den Fusion-ADR:** Ein Datenport (N, Q) unterscheidet sich von einem Lichtport: Er
hat keine Richtung und keine Leistung, wohl aber eine Wellenlänge (n(z) gilt nur bei der λ des
MD-Laufs), eine Streuung über Replicas und eine Lage relativ zur Sensoroberfläche. Die Wahl der
Beleuchtungsseite ist eine Spiegelung (z → −z), keine Drehung – für Orientierungen von Dipolen
wichtig.

## PS1, PS2: Phasenraum-Übergang (Scattuccino S9b-1)

`rtt_fusion.phasespace`: Husimi-Verteilung des Feldes (Gauß-Fenster σ, Kurzzeit-FFT nur in den
gezogenen Fenstern, speicherarm), Pakete mit Ort, Richtung, Gewicht, Stokes; Kopplung in eine
Gauß-Mode über die Wigner-Dichte der Mode (Entscheidungen D8, D10 in Scattuccino #22).

- Kollimierter Gauß-Strahl (w₀ = 30 µm, σ = 10 µm, 2·10⁵ Pakete): Varianzen in Ort und Wellenzahl
  = Wigner + Fenster + Zellenzittern auf 0,1–0,5 %; Leistung exakt; Kopplung in dieselbe Mode
  0,385 = Π[(v_x,m + v_x,Q)(v_k,m + v_k,Q)]^(−1/2) (die Glättung verringert die Kopplung kohärenten
  Lichts – ballistisches Licht wird deshalb über das Feld gekoppelt, S9b-3).
- Fokussierter Strahl (w₀ = 60 µm, f = 1 mm, NA ≈ 0,06): Varianz der geradlinig weitergeführten
  Pakete in 0,5/1,0/1,5 mm gegen die Wellenausbreitung plus Fensterverbreiterung σ² + z²/(4σ²k₀²):
  0,1 / 0,8 / 0,6 %.
- **Befund für D9:** Im Fokus (1 mm hinter der Übergabe) ist der Paketfleck rms 12 µm breit, der
  Wellenfokus 2 µm – die Fensterverbreiterung dominiert. Die Übergabe gehört an
  oder hinter den Fokus, oder der Fokus in den wellenoptischen Bereich; das kleinste Verschmieren
  bei σ_opt = sqrt(z/(2nk₀)).

## MT1–MT3: Materialdaten für den Path Tracer (R36)

Raytatouille Fusion ADR 0011, Stufe M1: das BSDF-Format zwischen Streusimulation (SpeckleBem,
hp-FEM) und Path Tracer. Gitter der Tests: θᵢ = 0°, 30°, 60°; θₒ in 45 Klassen zu 2°, Δφ in 36
Klassen zu 5°; λ = 0,45 / 0,55 / 0,65 µm.

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| MT1 | Σ ∫cos θ dω über alle Klassen | π (geschlossen) | relativ 10⁻¹⁴ |
| MT1 | Lambert-Albedo 0,7 bei jedem θᵢ, Energiebilanz | 0,7 bzw. 1 | relativ 10⁻¹³ |
| MT2 | Albedo des GGX-Leiters (F₀ = 0,9, Rauheit 0,5, α = 0,25) bei θᵢ = 0°, 30°, 60° | Quadratur über den Halbvektor (1 500 × 3 000 Punkte), unabhängig von den Klassen | Abweichung < 0,2 % |
| MT3 | Datei `.bsdf` schreiben und lesen | bitgenau gleich | ✅ |

Die Prüfung `Bsdf.check` weist Daten zurück, deren Bilanz R + T + gestreut + A um mehr als die
Toleranz (Vorgabe 1 %) von 1 abweicht; Transmission ohne Brechzahl dahinter wird abgewiesen.

### MT4–MT6: Umrastern und Mischen (R36b)

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| MT4 | gestreute Leistung je θᵢ nach dem Umrastern von 45 × 36 auf 60 × 24 Klassen | unverändert (Klassen werden über ihre Überdeckung in (sin²θ, Δφ) gemittelt, dem Maß von cos θ dω) | relativ 10⁻¹² |
| MT4 | Umrastern auf θᵢ = 15°, λ = 0,5 µm (Mitte der Gitterpunkte) | Mittel der vier Nachbarn (bilinear) | relativ 10⁻¹² |
| MT5 | Lambert 0,2 und 0,8 (anderes Gitter) mit Gewicht 0,25 gemischt | 0,35, Bilanz 1 | relativ 10⁻¹² |
| MT6 | Mischen zweier Flächen mit verschiedener Brechzahl dahinter | abgewiesen | ✅ |

### MT7–MT10: Raue Flächen, Näherung (R36c)

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| MT7 | Reflexionsgrad bei senkrechtem Einfall, n = 1,5 und n = 0,13 + 3i | \|(n − 1)/(n + 1)\|² | relativ 10⁻¹² |
| MT8 | ∫ S d²f der Gauß- bzw. Exponential-PSD (σ = 2 nm, ℓ = 1 µm) | σ² | 10⁻⁹ bzw. 2 · 10⁻³ (abgeschnittener Ausläufer) |
| MT8 | Höhenkarte 512 × 512 aus spektraler Synthese (σ = 3 nm, ℓ = 2 µm): rms und PSD bei kleinen f | 3 nm; PSD der Vorgabe | 8 % bzw. 25 % (Stichprobe) |
| MT9 | gestreute Leistung bei senkrechtem Einfall, Silber-ähnlich, σ = λ/500, ℓ = 6λ | TIS = R₀ (4πσ/λ)² (Davies) | 0,03 % |
| MT9 | kohärenter Anteil | R₀ exp(−(4πσ/λ)²) | relativ 10⁻⁷ |
| MT10 | BRDF f(20° → 50°) = f(50° → 20°), Glas, Exponential-PSD | Reziprozität | relativ 10⁻¹² |
| MT10 | kohärente Transmission in Glas n = 1,5 bei senkrechtem Einfall | 1 − 0,04 | relativ 10⁻¹² |

Außerhalb von σ ≪ λ streut die Näherung mehr, als die glatte Fläche reflektiert: Der gestreute Anteil
wird dann so verkleinert, dass die Bilanz stimmt, und der Faktor steht in der Herkunft
(`scattered_scaled_by`).

### MT11–MT13: SpeckleBem-Läufe für raue Flächen (R36d)

Ohne SpeckleBem: Ergebnisordner mit bekannter Lösung und ein Ersatzpaket mit SpeckleBems API.

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| MT11 | Job: ε in SpeckleBems Konvention, Einheiten, Netz λ/10, Anzahl der Fälle | ε = conj((n + ik)²), Im ε < 0; m; 1 × 40 × 2 × 2 Fälle | ✅ |
| MT12 | 40 Realisierungen: kohärente Gauß-Keule (Reflexionsgrad 0,6) an der Spiegelrichtung plus Lambert-Anteil 0,3 mit Zufallsphase | kohärent 0,6, gestreut 0,3, BRDF flach 0,3/π, Bilanz 1 (Rest absorbiert) | < 3 %; Streuung der Klassen < 20 % |
| MT12 | fehlende Läufe, Läufe eines anderen Jobs (Fingerabdruck), eine Realisierung | abgewiesen | ✅ |
| MT13 | das geschriebene Laufskript mit dem Ersatzpaket: 16 Fälle, Wiederaufnahme, Import | gestreut 0,4 (Vorgabe des Ersatzes); zweiter Start rechnet nichts | 6 % (4 Realisierungen) |

Der kohärente Anteil wird je Richtung erwartungstreu geschätzt, \|⟨F⟩\|² − s²/N, und erst nach dem
Integrieren auf ≥ 0 begrenzt (sonst zählte das Rauschen eines kleinen Ensembles als kohärent). Die
BRDF einer Klasse ist das cos-gewichtete Mittel über die Fernfeldrichtungen darin (unabhängig davon,
wie viele Richtungen eine Klasse trifft), danach auf die gestreute Leistung der Läufe skaliert.

### MT14–MT18: Lacke aus Partikeln in Bindemittel (R36e)

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| MT14 | `mie_particle`: TiO₂-ähnlich (2,7 + 0,01i / 2,5) r = 120 nm in n = 1,5 bei 450/650 nm: σ_sca, σ_abs, Form der Phasenfunktion | `tests/mie_reference.py` (unabhängig) | 10⁻⁹ / 10⁻⁶ / 10⁻⁸ |
| MT15 | CliffordBem-Kugel (gekrümmt, Stufe 3, 6 Orientierungen) gegen Mie | Mie | σ_sca 0,3 %, g 0,01, Phasenfunktion 5 %; σ_abs 10 % (Differenz σ_ext − σ_sca eines schwachen Absorbers) |
| MT16 | klares Bindemittel n = 1,5 auf Lambert-Grund ρ = 0,6, θᵢ = 0° und 45° | kohärent: Fresnel; diffus: Saunderson T ρ (1 − rᵢ)/(1 − ρ rᵢ) | 10⁻¹² bzw. 1 % |
| MT17 | Schicht τ = 1, Albedo 0,9, Henyey–Greenstein g = 0,6, n = 1,5, Grund ρ = 0,5: gestreute Leistung und ihre Verteilung auf drei Austrittsbänder zu 30° | Monte-Carlo-Photonenlauf im Test (2 · 10⁵ Photonen) | 2 % bzw. 5 % |
| MT18 | verlustfreie Schicht auf weißem Grund | R + gestreut = 1 | 2 · 10⁻⁴ (24 Knoten) |

Die Quadratur wird am kritischen Winkel geteilt: Mit einer einzigen Gauß-Regel über (0, 1) schwankte
die Energiebilanz zwischen 0,989 und 1,055 (16–48 Knoten), geteilt liegt sie bei 0,9993–1,00001.

### MT19–MT21: Untergründe des Lacks (R36f)

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| MT19 | Lambert-Untergrund 0,6 als BSDF-Tabelle | = Albedo 0,6 als Zahl | 10⁻⁹ |
| MT20 | klares Bindemittel n = 1,5 (k = 0 und 2 · 10⁻⁵) über poliertem Silber 0,12 + 3,3i, θᵢ = 0° und 45° | R₁ + (1 − R₁)² Rₛ a/(1 − R₁ Rₛ a), a = exp(−2 μ_a d/cos θ_t) (inkohärente Mehrfachreflexion, geschlossen) | 10⁻⁹; diffus < 10⁻⁶ |
| MT21 | Klarlack ohne Partikel über einer roten Lambert-Tabelle (450, 550, 650 nm) | Wellenlängen des Untergrunds; je Wellenlänge = Albedo als Zahl | 10⁻⁹ |
| MT21 | verlustfreie Schicht über einem idealen Spiegel (Tabelle mit R = 1) | R + gestreut = 1 | 3 · 10⁻³ |
| MT21 | Schicht τ = 0,55 über Silber: alles austretende Licht (gestreut oder nicht) | Monte-Carlo-Photonenlauf (Spiegelung am Metall mit dessen Fresnel-Reflexionsgrad) | 2 %; kohärenter Anteil jenseits der Deckfläche > 0,1 |

Licht, das zwischen Deckfläche und spiegelndem Untergrund nicht gestreut wird, bleibt spiegelnd: In
jedem Fourier-Modus wird dieser diagonale Anteil e^(−2τ/μ) Rₛ/(1 − R_int e^(−2τ/μ) Rₛ) vom diffusen
Kern abgezogen und dem kohärenten Reflexionsgrad zugeschlagen (sonst stünde ein Spiegelbild als
verschmierter Fleck in der BRDF).

### MT22–MT23: raue Lackoberfläche (R36g)

Die Oberfläche als GGX-Mikrofacetten-Grenzfläche (Walter et al. 2007) mit Rauheit α: Reflexion
außen, Transmission in beide Richtungen und innere Reflexion (Totalreflexion eingeschlossen) als
Operatoren in Fourier-Moden. Jede Spalte trägt den exakten Fluss ihrer Richtung (Integral über die
Mikrofacetten-Normalen, im Maß D(h) cos θ_h glatt für jedes α); was die Einfachstreuung an den
Facetten verliert, geht anteilig an Reflexion und Transmission zurück (die Grenzfläche ist
verlustfrei). Die Kerne werden über die Zellen der Knoten gemittelt (Grenzen: kumulierte
Gauß-Gewichte), damit schmale Keulen ihren Fluss behalten.

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| MT22 | α = 0,05, klares Bindemittel 1,5 über Lambert 0,8 | glatte Oberfläche (R + gestreut) | 1 % (0,6339 / 0,6328) |
| MT22 | verlustfreier Lack über weißem Lambert, α = 0,1 / 0,3 / 0,6; über idealem Spiegel, α = 0,2 | alles kommt zurück | 2 · 10⁻³ / 3 · 10⁻³ |
| MT23 | α = 0,3, streuende Schicht (τ = 0,55, g = 0,6) über Lambert 0,5, θᵢ = 0° und 45° | Monte-Carlo-Photonenlauf mit Mikrofacetten-Sampling (verlustfrei normiert, eigene Tabelle) | Reflexion 0,7–1,2 % (Toleranz 2 %); mittlerer Austrittskosinus 0,001 (0,01) |

### MT24–MT26: doppelbrechende Partikel (R36h)

Näherung: drei isotrope Mie-Kugeln, eine je Hauptbrechzahl (einachsig n_o, n_o, n_e), Querschnitte
gemittelt, Phasenfunktionen nach Streuung gewichtet. Rigoros: hp-FEM (Nédélec-Elemente auf
`box_with_ball`, Box-PML, Streufeld-Formulierung), eine Faktorisierung je Wellenlänge, Orientierungen
als Einfallsrichtungen einer Lebedev-Regel (beide Polarisationen), Fernfeld nach Stratton–Chu,
σ_ext aus dem optischen Theorem. Ein gut aufgelöster Lauf braucht einige 10⁵ Unbekannte je
Wellenlänge: ein Job für einen Server (`write_job`, Skript mit dem Quelltext von
`_solve_wavelength`, `particle_from_runs`).

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| MT24 | isotroper Kristall (drei gleiche Brechzahlen) | `mie_particle` | 10⁻¹² |
| MT24 | einachsige Kugel 2 nm (x ≈ 0,034), n_o = 2 + 0,02i, n_e = 2,6 + 0,05i | Rayleigh, geschlossen: σ = (8π/3) k⁴ a⁶ ⟨\|β\|²⟩, σ_abs = 4π k a³ ⟨Im β⟩, p = 3/(16π)(1 + μ²) | 3 · 10⁻³ |
| MT25 | Lebedev-Regeln 6 / 14 / 26 | Kugelmittel aller Monome bis Grad 3 / 5 / 7 | 10⁻¹⁴ |
| MT25 | Job: Tensor im Partikelsystem (symmetrisch, Eigenwerte n_i²), Skript übersetzbar, Ergebnisse zurück (σ_abs = σ_ext − σ_sca, Phasenfunktion), fremder Fingerabdruck abgewiesen | – | exakt |
| MT26 | hp-FEM (RTT_HEAVY=1, Server): Kugel n = 2, ka = 2, zwei Zellen je Radius, p = 3, 6 Orientierungen | Mie | Toleranz σ_sca 1 %, g 0,01 – Server-Lauf steht aus |
| MT26 | hp-FEM (RTT_HEAVY=1, Server): einachsige Kugel ka ≈ 0,5, 26 Orientierungen | Näherung (im Rayleigh-Grenzfall exakt) | Toleranz σ_sca 3 %, σ_abs 5 % – Server-Lauf steht aus |

## TE1–TE2: Schichten in `hpfem.thermoelastic` (#178 S1, #175 L1)

Achsensymmetrisches Modell des Blocks (Konzept #165): Substrat bis zur Tiefe des Gebiets, Boden
eingespannt, Oberseite und Rand r = R frei; Höhen u_z zum Licht positiv (der Körper liegt bei z < 0).

**Einachsige Dehnung bei isotroper Eigendehnung** (Hookesches Gesetz, Herleitung für TE1 und TE2):
Eine Schicht mit der Eigendehnung ε* I (Schrumpf: ε* = −s; Wärme: ε* = α ΔT), seitlich behindert
(ε_rr = ε_θθ = 0) und oben frei (σ_zz = 0). Mit den elastischen Dehnungen e = ε − ε* I gilt
e_rr = e_θθ = −ε*, und σ_zz = λ (e_rr + e_θθ + e_zz) + 2μ e_zz = 0 gibt e_zz = 2λ ε*/(λ + 2μ)
= 2ν ε*/(1 − ν). Die gesamte Dehnung in der Dicke ist ε_zz = e_zz + ε* = ε* (1 + ν)/(1 − ν), die
Dickenänderung Δd = d ε* (1 + ν)/(1 − ν); für ν → 0,5 geht sie gegen 3 ε* (Volumenänderung).

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| TE1 | Harzfilm 10 µm (E 3 GPa, ν 0,35), Schrumpf s = 1 %, auf Silizium bzw. einem 1000-mal steiferen Substrat, Gebiet 1 mm | Mitte: u_z = −s d (1 + ν)/(1 − ν); der freie Filmrand zieht mit σ d am Substrat (σ = E_f s/(1 − ν_f)), ein Ring tangentialer Linienkraft verschiebt die Mitte eines Halbraums um höchstens (1 + ν_s)(1 − 2ν_s) σ d/E_s (Cerruti), relativ ≤ 0,5 E_f/E_s | Si 4,5e-3 (Toleranz 1,2e-2), steif 2,0e-4 (5e-4); der Fehler fällt mit E_f/E_s |
| TE1 | Schrumpf 0; Schrumpf und Heizung zusammen | ohne Schrumpf; Summe der Einzelrechnungen (linear) | 1e-12; 1e-9 |
| TE1 | Karte s(r) der obersten Schicht (Eingang `shrinkage`): gleichmäßig | wie der Parameter `shrinkage` | 1e-9 |
| TE2 | Harzfilm 5 µm (κ 0,2, ρc 1,8e6, α 60e-6, ν 0,35, n 1,55, dn/dT 1e-4) auf Silizium, Fleck 8 μ breit, 1 kHz | Mitte: 1D-Welle θ = A e^(−σz) + B e^(σz) im Film, einachsige Dehnung: Δd = α (1 + ν)/(1 − ν) ∫θ dz, Δ(OPL) = [dn/dT + n α (1 + ν)/(1 − ν)] ∫θ dz; Fehlerschranke der Querdehnung des Substrats 2ν (1 + ν_s) α_s \|θ(d)\|/((1 + ν) α \|θ̄\|) = 1,8e-3 | Δd 1,5e-4, thermooptisch 7e-5, Δ(OPL) 1,2e-4 (Toleranz 3,8e-3 bzw. 2e-3); Phase ≤ 0,03° (0,3°) |
| TE2 | schrumpfender durchsichtiger Film (TE1, steifes Substrat), ohne Heizung | Δ(OPL) = n Δd; Substratoberseite bleibt | 2e-5 (5e-4); 2e-4 von Δd |
| TE2 | Block: oberste Grenzfläche, Fehler im Stapel | = `height`; Brechzahl am Substrat, durchsichtig unter undurchsichtig, dn/dT ohne n abgewiesen | exakt |
| TE2 | Brechzahlanteil `index_path` (#175 L2): moduliert (wie oben), ohne Heizung, Block | Betrag von (dn/dT) ∫θ dz; 0; `optical_path` − n (u_oben − u_unten) | 2e-3; exakt 0; 1e-9 |

## BP1–BP4: gefügtes Bauteil `hpfem.bonded_part` (#179, Stufe B1)

Achsensymmetrisches Modell (Adapter `hpfem_thermoelastic`, `radii`): ein zylindrisches Bauteil
(Radius a, Höhe h) auf einer Klebschicht (Dicke t, Radius a_k) auf dem Substrat, das bis zum Rand
r = R und zur Tiefe R des Gebiets reicht (unter der Oberseite des Bauteils). Die Zellen jenseits
der Radien fehlen im Netz: Bauteilmantel, Schichtrand und Substratoberseite daneben sind
adiabatisch und spannungsfrei, die Heizung tritt nur durch die Oberseite des Bauteils ein. Der Hub
ist die mittlere Verschiebung der Oberseite längs der Achse, ū = ∫ u_z dA / A (Gauß–Legendre mit
p + 1 Punkten je Zellkante, exakt für das FE-Feld), die Restverformung u_z − ū; die Kippung ist
aus Symmetrie null. Test: `test_hpfem_thermoelastic.py`.

**BP1 – Schrumpf einer dünnen Klebschicht unter einem steifen Bauteil.** Zwischen zwei starren,
ebenen Flächen ist die Schicht seitlich behindert (ε_rr = ε_θθ = 0); abseits des Rands hängt nichts
von r ab, und mit u_r ≡ 0 sind alle Gleichgewichtsbedingungen erfüllt. Das Bauteil ist frei, also
trägt die Schicht im Inneren keine Normalspannung, σ_zz = 0: das ist die einachsige Dehnung aus
TE1–TE2 mit ε* = −s, der Hub ū = −s t (1 + ν)/(1 − ν) (Quelle uniaxial-eigenstrain). Am freien
Rand entspannt sich ein Streifen etwa der Breite t (Flächenanteil 2t/a); der relative Fehler
fällt daher wie t/a. Abnahme: |Fehler| < t/a für a/t = 25, 50, 100 und Konvergenz erster Ordnung,
Fehler(25)/Fehler(100) = 4 auf 10 %. Bauteil (Höhe a/2) und Substrat 1000-mal steifer als die
Schicht (E 3 GPa, ν 0,35), t = 10 µm, s = 1 %, Gebiet 10 a.

**BP2 – gleichmäßige Temperaturänderung bei einem Ausdehnungskoeffizienten.** Haben alle Stoffe
dasselbe α (E und ν verschieden) und ändert sich die Temperatur überall um ΔT, so ist
u = α ΔT (r, z − z_Boden) spannungsfrei: die Dehnung α ΔT I ist die Eigendehnung, Gleichgewicht und
spannungsfreie Ränder gelten mit σ = 0, und mit gleitendem Boden (nur u_z = 0) sowie u_r = 0 auf der
Achse sind alle Randbedingungen erfüllt (Quelle free-thermal-expansion). Das Feld ist linear, liegt
also im FE-Raum: exakt bis auf Rundung. Hub α ΔT R, Hub über der Substratoberseite am Rand des
Gebiets α ΔT (h + t). Mit eingespanntem Boden ist der Substratblock verspannt (der Hub weicht um
34 % ab) – deshalb gleitet der Boden des Blocks in der Vorgabe.

**BP3 – Bauteil so breit wie das Gebiet.** a = a_k = R ist dieselbe Randwertaufgabe wie der
Schichtstapel von `hpfem.thermoelastic` (anderes, an den Rändern verfeinertes Netz): Glas 50 µm,
Epoxid 10 µm mit Schrumpf 0,2 %, Silizium, Gauß-Fleck 10 mW (Radius 50 µm), R = 2 mm.

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| BP1 | Hub, a/t = 25 / 50 / 100 (p = 3; 6900 / 8900 / 10900 Freiheitsgrade) | −s t (1 + ν)/(1 − ν) = −0,208 µm | −1,22e-2 / −6,14e-3 / −3,12e-3 = −0,31 t/a (Toleranz t/a); Verhältnis 3,93 (4 ± 0,4); mit p = 4 −0,31 t/a ebenso |
| BP1 | Restverformung des steifen Bauteils (RMS) | 0 (eben bis auf E_k/E_b) | 1,3e-4 · \|ū\| (Toleranz 1e-3) |
| BP2 | Hub, Restverformung, Sichtfläche, Hub über dem Substrat (ΔT = 20 K, α = 5e-6, Klebschicht breiter als das Bauteil, R = 5 mm) | α ΔT R; 0; α ΔT (R − Tiefe); α ΔT (h + t) | 2e-13; 7e-15; 1,5e-12 (Toleranz 1e-9) |
| BP2 | Block: ΔT = −40 K, ein α, Ausgang `motion` | `stroke_over_substrate_nm` = α ΔT (h + t) | 1e-9 |
| BP3 | absorbierte Leistung, Temperatur der Mitte, u_z der drei Grenzflächen in der Mitte | Schichtstapel (`radii` ohne Rand) | 2,6e-6 (Toleranz 1e-4); 3,1e-6 (1e-3); ≤ 6,7e-6 der größten Verschiebung (1e-3) |
| BP4 | Block: Glasbauteil 0,5 × 0,3 mm auf 10 µm Epoxid auf Silizium, 10 mW | Ausgänge vollständig, Restverformung neben dem Bauteil NaN, Hub > 0, eine Lösung je Parameter; Fehler (Radius 0, negative Dicke, Schrumpf oder ΔT bei Modulation, unbekannte Lagerung, Brechzahl) abgewiesen | Hub 4,05 nm, Restverformung RMS 3,9 nm (16 000 Freiheitsgrade, 2 s); bei 10 Hz Hub 0,56 nm, Phase 88,9° (4 s) |

Grenzen: keine Kehle (die Schicht endet senkrecht), kein Kontakt und keine Ablösung am
Schichtrand (linear-elastisch), keine Konvektion (Biot-Zahl h a/κ ≈ 10⁻² für ein Bauteil von 1 mm
bei h = 10 W/(m² K) und κ ≈ 1 W/(m K)), Lagerung des Bauteils beim Aushärten nicht modelliert
(frei), keine Kippung (B2, 3D). Bei Modulation hoher Frequenz wird das Netz in der Wellenzone fein
(1 kHz: etwa 21 000 Freiheitsgrade komplex, 16 s).

## CN1–CN9: Kamerarauschen (#174)

Block `analysis.camera_noise`, lineares Kameramodell nach EMVA 1288 (Quelle emva1288). Sollwerte
aus dem Modell, im Test mit den SI-Konstanten gerechnet; gleichmäßiges Bild 200 × 200 Pixel
(0,01 mm), λ = 0,5 µm, t = 1 ms, η = 0,5, σ_r = 5 e⁻, Dunkelstrom 2000 e⁻/s (2 e⁻). Toleranz der
Stichproben: fünf Standardfehler (Mittelwert sqrt(σ²/M), Varianz sqrt(2/M) σ², EMVA Gl. 19),
fester `seed`; mit 30 weiteren Seeds geprüft. Test: `test_camera_noise.py`.

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| CN1 | 2000 Photonen je Pixel, Elektronen und DN (2 e⁻/DN, Offset 100) | Mittel 1002 e⁻, Varianz 1027 e⁻²; 601 DN, 256,83 DN² | 1001,95 e⁻ / 1021,3 e⁻² (Toleranz 0,8 e⁻ / 3,5 %) |
| CN2 | Photonentransfer, 4 Streifen η μ_p = 500 … 4000 e⁻ | Steigung 1, Achsenabschnitt σ_r² | Steigung 0,993 (Toleranz 0,05) |
| CN3 | 4 Bilder gemittelt | Varianz / 4, `sigma` = sqrt(1027/4) | im Rahmen der Toleranz; `sigma` exakt (10⁻¹²) |
| CN4 | 5002 e⁻ bei Sättigungskapazität 1000 e⁻; 8 bit, 1 e⁻/DN; Bestrahlungsstärke 10⁶ W/mm² | Mittel 1000 e⁻, Varianz σ_r²; alle Pixel 255 DN; genau die Sättigungskapazität | ✅, Hinweis im `note`, Anteil 1 |
| CN5 | kein Licht | Mittel 2 e⁻, Varianz 27 e⁻² (ohne Dunkelstrom 0 und 25) | ✅ |
| CN6 | gleicher Seed, anderer Seed, anderes Bild | bitgleich; Korrelation der Residuen 0 | bitgleich; \|r\| < 5/√M |
| CN7 | `noise` = `expectation` | η μ_p + μ_I t, σ aus Gl. 14 / Anzahl Bilder, DN ungerundet | 10⁻¹² |
| CN8 | Nachweisgrenze | μ_p.min nach Gl. 26; Bild bei der Schwelle hat SNR 1 (1 und 16 Bilder) | 10⁻¹² |
| CN9 | Quelle → `optics.detector` → `analysis.camera_noise` → `display.image` | Erwartungswert 1002 e⁻, Einheit e⁻ in der Anzeige | 10⁻⁶ |

## TR1–TR6: Thermoreflexion am Spiegel (#177, Stufe 1)

Eingang `temperature` (Datentyp `temperature_map`) und Parameter `thermoreflectance` C_TR von
`rtt.mirror`: R = R₀ (1 + C_TR ΔT), Amplitudenfaktor √(1 + C_TR ΔT) je Reflexion an der Fläche am
Auftreffpunkt (Quelle farzaneh-tr; nur Betrag, nicht Phase). System: Michelson aus Raytatouilles
Referenzen (`tests/data/michelson.rtt.json`, 5 mm Strahl, 30 Ringe, Kamera 64 × 48 auf 8 × 6 mm);
Testspiegel und Kamera stehen beide bei (−90°, 0, 0), der Strahl läuft längs ihrer Normalen: Pixel
(u, v) sieht den Spiegelpunkt (x, y) = (u, v). Test: `test_thermoreflectance.py`.

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| TR1 | gleichmäßiges ΔT, Referenzarm stumm; ganze Pfade, knotenweise (1 + C_TR ΔT = 0,99) und Felder H (1 mm Gauß-Strahl, 1,1) | Bild × (1 + C_TR ΔT) | 1e-12 bzw. 1e-9 (gemessen ≤ 1,4e-15, H 2,2e-15) |
| TR2 | Gauß-Fleck ΔT₀ = 20 K, w = 1 mm bei (0,8; −0,5) mm, C_TR = 1e-4 /K | (heiß − kalt)/(kalt · C_TR) = ΔT(u, v) im beleuchteten Inneren (952 Pixel); gespiegelt in x oder y passt nicht | 1e-2 ΔT₀ (gemessen 6,1e-3; Schranke der linearen Interpolation über die Strahldreiecke ½ R² max\|∂²ΔT\| = 7,1e-3, R ≤ 0,060 mm, Quelle lin-interp-triangle) |
| TR2 | knotenweise gegen ganze Pfade, mit und ohne Höhenkarte (#173) am selben Spiegel | dasselbe Bild | 1e-9 (gemessen 1e-15); mit Höhenkarte 1e-7 (gemessen 4,3e-9: Neigung der Karte, vektorielles Bild knotenweise, W43) |
| TR3 | Michelson, vier Referenzstellungen λ/(8 n) (n der Luft aus Raytatouille), C_TR ΔT = −0,5 | Phase unverändert; Kontrast V = 2 √(I₁ I₂)/(I₁ + I₂) mit den Armen einzeln (je der andere stumm) = 0,9428 | Phase 1e-9 rad (gemessen 3e-14), Kontrast 1e-9 (gemessen 1,8e-10), kalt V = 1 (2e-10) |
| TR3 | Sinus-Höhenkarte (A = 30 nm, #173) plus Gauß-Fleck (C_TR = 1e-2 /K) | Phase = die der Höhenkarte allein; Kontrast sinkt im Fleck | 1e-9 rad (gemessen 9e-16); Kontraständerung 3,6e-3 |
| TR4 | ohne Verbindung (C_TR ≠ 0), mit Verbindung und C_TR = 0; Karte mit NaN; 1 + C_TR ΔT < 0; Höhenkarte am Eingang `temperature` | Bild wie ohne Karte; `exec.param`; `graph.data_type_mismatch` | bitgleich |
| TR5 | zwei Michelson als zwei Quellen (#176, beide mit Fläche `M2`), Temperatur am Testspiegel des einen bzw. des anderen | Kamera des anderen Systems unverändert, die des heißen ändert sich | bitgleich |
| TR6 | `hpfem.thermoelastic`, `hpfem.bonded_part`: Ausgang `temperature_map` | Werte der Ansicht `temperature` auf dem Raster von `height`; eine Lösung für alle Ausgänge | exakt (ohne hp-FEM übersprungen; `test_hpfem_thermoelastic.py`) |
| TR7 | Phase der Reflexion (Stufe 2): gleichmäßig ΔT = 30 K, C_φ = 0,02 rad/K am Testspiegel; vier Referenzstellungen λ/(8 n): Streifenterm B cos(Θ − m π/2), gemessene Phase −Θ | Phase um −C_φ ΔT = −0,6 rad verschoben, Kontrast 1, Bild jedes Arms allein unverändert; ganze Pfade, knotenweise, Feld (H); mit C_TR = −1e-2 zusammen: Phase −1 rad und Kontrast 2√0,5/1,5 | 5e-9 rad (gemessen 4,7e-10 ganze Pfade, 7,0e-10 knotenweise; Rundung der rund 200 mm Weg); Kontrast 3e-10 |
| TR8 | wie TR7 bei 0,5 µm (Schritte λ/(8 n) bei dieser Wellenlänge) | wieder −C_φ ΔT – gleiche Phase bei jeder Wellenlänge, anders als eine Höhe (∝ 1/λ) | 5e-9 rad (gemessen 8,2e-10) |
| TR9 | Gauß-Fleck ΔT₀ = 20 K (wie TR2), C_φ = 0,02 rad/K | Phasenkarte / (−C_φ) = ΔT(u, v); Schranke der linearen Interpolation des optischen Wegs 7,1e-3 ΔT₀ (TR2); knotenweise = ganze Pfade | 1e-2 ΔT₀ (gemessen 6,1e-3); knotenweise 8,6e-11 der Spitze (1e-9) |

Grenzen: C_TR und C_φ (Stufe 2) unabhängig von Einfallswinkel, NA, Polarisation und Wellenlänge, keine Thermoreflexion durchsichtiger Schichten
(dn/dT, #175); bei modulierter Heizung wirkt die Amplitude der Karte statisch. Offen aus der
Abnahme des Issues: die Kette mit dem Referenzfall Epoxid auf Aluminium (hp-FEM-Lauf, auf dem
Server).

## L2a–L2e: Probe als Schichtsystem (#175, Stufe L2)

Die Probe im Messarm ist ein Raytatouille-Element `lens` mit den Flächen S1 (Oberseite der
Schicht), S2 (Schicht/Substrat), S3 (Unterseite des Substrats), importiert ein `rtt.section`
mit den Eingängen `interfaces` (Höhenkarten der Flächen von oben nach unten) und `index_path`
(Weg durch die Brechzahländerung, einfacher Durchgang); Konvention in `docs/konventionen.md`
(„Schichtproben“). Die zwei Reflexe sind Pfade des Systems: `top` {S1 reflect} und `layer`
{S1 refract, S2 reflect, S1 refract}. System: Michelson aus `tests/data/michelson.rtt.json`,
Testspiegel durch die Probe ersetzt, Medium Vakuum (eine Spiegelverschiebung z verlängert den Arm
um genau 2 z), Schicht n = 1,5 und d = 0,1 mm auf `CONST:1.2,7.0`. Test:
`test_layered_sample.py`.

**Zwei Korrelogramme (L2b).** Weißlicht aus diskreten Wellenzahlen k mit der Leistung w_k; der
Reflex mit der Phase φ(k) gibt beim Verschieben des Referenzspiegels um z den Wechselanteil
Σ_k w_k |r_ref r| cos(φ(k) − 2 k z). Die Hüllkurve liegt bei stationärer Phase,
z = φ′(k)/2; für den Schichtreflex φ = 2 k n(k) d, also z = d (n + k dn/dk) = d (n − λ dn/dλ)
= n_g d (Gruppenindex). Genauer: der Schwerpunkt von |Γ(z)|² mit Γ(z) = Σ_k a_k e^(i(φ_k − 2kz))
ist das mit a_k² gewichtete Mittel von φ′(k)/2 (Parseval für das Paar z ↔ 2k), a_k ∝ w_k. Sollwert
also Σ w_k² n_g(k) d / Σ w_k², n_g aus der Sellmeier-Formel von N-BK7 (Quelle schott-nbk7,
zentrale Differenz). Der Abstand der Oberseite (z = 0) gegen die Phasenbrechzahl n d ist
(n_g − n) d = 95 nm für d = 4 µm – der Test unterscheidet beide. Raytatouille nimmt die Brechzahl
eines Katalogglases relativ zu Luft mal n_Luft(λ) ≈ 1 + 2,7e-4; das verschiebt den Abstand um
1,7 nm (in der Toleranz, nicht im Sollwert).

**Frei dehnbare Platte (L2d, Herleitung).** Eine Schicht der Dicke d und Brechzahl n auf ihrem
Substrat, gleichmäßig um ΔT erwärmt, seitlich frei: die Wärmedehnung ist verträglich, ε_zz = α ΔT
(Quelle free-thermal-expansion), die Dicke wächst um Δd = α ΔT d, die Brechzahl um Δn = (dn/dT) ΔT.
Bei senkrechtem Einfall ist der OPL des Schichtreflexes, bezogen auf den Reflex an der Oberseite
(der Weg bis zur Oberseite ist beiden gemeinsam), 2 n d; erwärmt 2 (n + Δn)(d + Δd) = 2 n d
+ 2 (n Δd + d Δn) + O(Δ²). Die Änderung ist 2 d (n α + dn/dT) ΔT, je einfachem Durchgang
d (n α + dn/dT) ΔT – der Ausdruck aus #175. Im Block: die Grenzflächen tragen Δd (Oberseite
+α ΔT d, Unterseite 0), der Eingang `index_path` d Δn. Seitlich behindert (Schicht auf einem
steifen Substrat) wird α zu α (1 + ν)/(1 − ν) (TE1–TE2), das rechnet `hpfem.thermoelastic`. Der
Vergleichswert aus Jewell, Askins, Aggarwal (1991) bleibt offen (Volltext nicht eingesehen; dort
geht es um die Platte in Transmission an Luft).

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| L2a | Import | ein `rtt.section` mit [S1, S2, S3]; `interfaces` nimmt nur `height_maps`, `index_path` nur `height_map` | exakt |
| L2a | gleichmäßige Karten h = λ/8 auf allen drei Flächen; auf S1 allein; [0, h] (S2 allein); Referenz um λ/16 versetzt | Bild wie Probe mit `drive` −h; wie S1 bei −h; wie S2 bei d − h | 1e-8 (gemessen 5,1e-10; 3,2e-11; 0) |
| L2b | Weißlicht: 13 Wellenlängen, Δk = 250/mm um λ₀ = 0,6 µm, Gewichte exp(−(k − k₀)²/(2σ²)), σ = 800/mm (Hüllkurve 1/e-Halbbreite 0,88 µm); BK7-Schicht d = 4 µm (n d = 6,1 µm) auf Metall; Abtastung ±2 µm in 64-nm-Schritten um beide Reflexe; Hüllkurve als analytisches Signal (FFT), Schwerpunkt von \|Γ\|² | Oberseite bei 0; Abstand n_g d (gewichtetes Mittel, 6,15 µm), nicht n d | 0,2 nm (Toleranz 5 nm); Abstand +2,0 nm (Toleranz 10 nm; davon 1,7 nm n_Luft); gegen n d 95 nm |
| L2c | gleichmäßiges Δ_n = 3λ/32 an `index_path`; nur Pfad `top`; nur Pfad `layer`; ganze Pfade und knotenweise | `top` bitgleich; `layer` wie der Referenzarm um 2 Δ_n kürzer (Spiegel −Δ_n) | bitgleich; 1e-8 (gemessen 4,6e-10, knotenweise 7,3e-10) |
| L2c | durchsichtiges Substrat (n = 1,6), Pfad durch S2 bis zur Reflexion an S3 | ein Durchgang hinab, einer hinauf: 2 Δ_n | 1e-8 (gemessen 2,0e-10) |
| L2c | Felder (H, 1 mm Gauß-Strahl), Pfad `layer` | wie Referenz −Δ_n | 1e-8 (gemessen 2,3e-10) |
| L2d | frei dehnbare Platte: n 1,5, α 6e-5/K, dn/dT −1e-4/K, ΔT 10 K, d 0,1 mm; Phase am Bildmittelpunkt aus vier Referenzstellungen (λ/8 im Vakuum), je Pfad einzeln | OPL(`layer`) − OPL(`top`) ändert sich um 2 d (n α + dn/dT) ΔT = −20 nm; `top` allein um −2 α ΔT d = −120 nm | 1e-9 mm (gemessen 6e-15 mm); `top` 1e-6 relativ |
| L2e | Kartenblock im Graphen, nicht verbunden; Nullkarten verbunden | Bild wie ohne | bitgleich; 1e-12 |
| L2e | zwei Michelson als zwei Quellen (#176), Karten an der Probe des einen bzw. des anderen | Kamera des anderen Systems unverändert, die eigene ändert sich | bitgleich |
| L2e | vier Karten für drei Flächen; `layer_bottom` = S1 | `exec.param` | ✅ |

Grenzen: Mehrfachreflexe in der Schicht nur, wenn das System dafür Pfade hat (sonst vernachlässigt;
der nächste Umlauf trägt R_oben · R_unten des ersten, 0,04 R_unten bei n = 1,5); keine
Airy-Summe für Schichten unter der Kohärenzlänge. Δ_n gilt für senkrechten Durchgang (Fehler
θ²/2, 2,2e-3 bei NA 0,1 in n = 1,5) und wird am unteren Auftreffpunkt gelesen; Reflexe an
Grenzflächen zwischen zwei durchsichtigen Schichten bekommen kein Δ_n. Die Phase der
Fresnel-Koeffizienten (Reflexion am Metall) tragen seit F1–F4 auch ganze Pfade; vorher fehlte sie
im skalaren Strahlbild (gemessen am Bildmittelpunkt, Pfad `layer` allein: 0,1414 ganze Pfade gegen
0,1431 knotenweise; mit 8 Ringen, 32 × 24 Pixeln 0,1342 gegen 0,1147) – jetzt gleich (F3).
Offen aus der Abnahme: die Kette mit dem Referenzfall Epoxid 0,1 mm auf Aluminium (hp-FEM
→ beide Reflexe, Rückgewinnung der Hebung und Lage des unteren Reflexes; hp-FEM-Lauf auf dem
Server) und der Vergleich der Platte mit Jewell et al.

## F1–F4: Phase der Fresnel-Koeffizienten im Strahlbild ganzer Pfade

Erreichen mehrere reine Raytatouille-Pfade einer Quelle einen Detektor, interferieren sie; das
Bild der unpolarisierten Quelle ist die inkohärente Summe zweier orthogonaler
Eingangspolarisationen, ½ Σ_p |Σ_Pfade a M e_p e^(ik₀OPL)|², M die Polarisationsmatrix
(`prt`) eines Strahls. Die Pfade laufen deshalb mit Raytatouilles Polarisationsstrahlverfolgung
als zwei Gruppen (Schlüssel 0 und 1), wie knotenweise und im Feld (H). Das skalare Bild
(Amplitude √Gewicht) nimmt im Interferenzterm zweier Strahlen γ = ⟨M₁, M₂⟩_F/(‖M₁‖ ‖M₂‖) = 1 an;
das gilt nur für M₂ = c M₁ mit c > 0 (Cauchy–Schwarz). Regel: haben alle Strahlen der Gruppe
|1 − γ| ≤ 2,5e-6 gegen den ersten (zwei beliebige Strahlen dann ≤ 1e-5: eine Phase von 1e-5 rad,
λ/600000, oder so viel Kontrast; unter der Genauigkeit des Strahlbilds selbst, W52), bleibt das
skalare Bild – ideale Spiegel und Teiler, ein um 1 mrad gekippter Spiegel (W9: 1e-6). Ein
einzelner Pfad bleibt skalar (exakt bis auf die Interpolation). Zeit (Michelson, 30 Ringe, 256²
Pixel): ideal 77 ms wie vorher, mit Metallprobe 158 ms statt 83 ms (zwei Gruppen im Bild).

System: der Michelson der Schichtprobe (L2, Vakuum, idealer Teiler und Referenzspiegel), die
Oberseite S1 der Probe am Ort des Testspiegels. Streifenphase ψ und Modulation B am Bildmittelpunkt
aus vier Stellungen des Referenzspiegels (λ/8 je Schritt, sein Arm 2·λ/8 länger: I_j = A
+ B cos(ψ − jπ/2)). Sollwert: Fresnel bei senkrechtem Einfall aus Vakuum, r = (1 − ñ)/(1 + ñ),
ñ = n + ik (Zeitfaktor e^(−iωt), `docs/konventionen.md`); in Convention A ist r_p = −r_s mit dem
mitgedrehten p-Vektor – dasselbe physikalische Feld für beide Polarisationen, die Matrix
r_s (I − k kᵀ). Raytatouilles idealer Spiegel verhält sich dabei wie r = −1 (dieselbe Phase wie
das Dielektrikum n = 1,5). Test: `test_fresnel_phase.py`.

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| F1 | Metallprobe (Aluminium 1,2 + 7,0i; Gold 0,2 + 3,4i) gegen n = 1,5 am selben Ort; ganze Pfade und knotenweise | Δψ = arg(r_Metall/r_1,5) = 0,276 bzw. 0,570 rad (vorher 0); B-Verhältnis \|r_Metall/r_1,5\| | 1e-8 (gemessen 8,8e-12 und 3,5e-11 rad; B 3,1e-11 und 5,4e-11) |
| F1 | Gold als Feld (H, 1 mm Gauß-Strahl) | wie oben; ψ wie im Strahlbild | 1e-8 (gemessen 2,0e-10 rad, B 1,9e-10; ψ 1,0e-12 rad) |
| F2 | Reflex an S2 unter der Schicht n = 1,5: Substrat 1,0 (r = +0,2) gegen 2,0 (r = −1/7) | Δψ = π (vorher 0), B-Verhältnis 1,4 | 1e-8 (gemessen 2,8e-14 rad, 1,1e-14) |
| F3 | Schichtprobe L2 (0,1 mm n = 1,5 auf 1,2 + 7,0i), Pfad `layer` bzw. `top` und `layer` mit Referenzarm | ganze Pfade = knotenweise (ganzes Bild) | 1e-9 (gemessen 1,2e-10 und 1,1e-10) |
| F4 | idealer Michelson; dielektrische Probe; Metallprobe; Regel an vorgegebenen Matrizen | eine skalare Gruppe, wie knotenweise; eine; zwei; c M (c > 0) gleich, −M, iM, ungleiche s/p-Beträge, Phase 5e-6 rad ungleich, 2e-6 rad gleich | 1e-12; exakt |
| F5 | Regel je Pixel an vorgegebenen Matrizen: Matrizen über die Strahlen veränderlich, in beiden Pfaden am selben Auftreffpunkt gleich | ohne Auftreffpunkte ungleich (gegen den ersten Strahl), mit gleich, unabhängig von der Reihenfolge; vertauschte Matrizen, −M ungleich | exakt |
| F5 | Michelson mit derselben Glaslinse in jedem Arm (n 1,5168, R ±51,68 mm, 4 mm dick, 20 mm vor dem Teiler): \|1 − γ\| gegen den ersten Strahl 5e-4 | eine skalare Gruppe; Bild gegen das (erzwungen) polarisierte nur um die Interpolation des Strahlbilds verschieden, fallend mit dem Strahlabstand zum Quadrat; eine Linse 5 mm verschoben: zwei Gruppen | 8 Ringe 4,7e-5, 16 Ringe 1,2e-5 der Spitze (Toleranz 3e-5, Abfall ≥ 3); 32 Ringe 4,7e-7 |
| F6 | Totalreflexion: Mach-Zehnder (Vakuum, ideale Teiler), Arm 1 um 90° in einem rechtwinkligen Glasprisma umgelenkt (Hypotenuse innen unter 45°), Arm 2 an einem idealen Spiegel (Phasenschritte λ/4); dasselbe Prisma mit idealem Spiegel auf der Hypotenuse als Bezug (gleiche Geometrie, gleicher Weg); ganze Pfade und knotenweise | Streifenterm Prisma / verspiegelt = (r_p − r_s)/2 (alle Reflexe in einer Ebene; Reflex diag(r_s, −r_p), idealer Spiegel diag(−1, −1); r_s, r_p nach Byrnes A mit n₂ cos θ₂ = i √(n₁² sin² θ₁ − 1)); N-BK7 1,5168: Betrag 0,3400, Phase −2,6115 rad; n 1,8: 0,5261, 3,0503 rad; das konjugierte Vorzeichen um ≥ 0,05 daneben | 1e-8 (gemessen 4,6e-12 bzw. 1,3e-12, beide Wege); Totalreflexion zwei polarisierte Gruppen, verspiegelt eine skalare |

Totalreflexion (F6) im Mach-Zehnder statt im Michelson: ein rückstrahlendes Dachkantprisma klappt
gegenüber einem Planspiegel eine Feldkomponente um, der unpolarisierte Streifenterm wäre dort fast
null. Die Regel vergleicht
zuerst jeden Strahl mit dem ersten; scheitert das, je Pixel (F5): jeden Strahl eines Pfads mit dem
nächsten Strahl jedes anderen Pfads am Detektor. Zwei gleiche Arme mit brechenden Linsen (Linnik
mit echten Objektiven) bleiben so skalar. Mit idealen Linsen (`ideal_lens`) ändern sich die
Matrizen nicht, dort genügte schon der erste Vergleich.

## CU1–CU6: Härtungsmodell `material.curing` (#178, Stufe S2)

Formmodell vom Härtungslicht zum Schrumpf (Quellen cure-first-order, lewoczko2017,
bogetti-gillespie), punktweise auf dem Raster des Bildes der Bestrahlungsstärke E (W/mm², negative
Werte als 0):

- Dosis D = E t in mJ/cm² (1 W/mm² · 1 s = 1 J/mm² = 10³ mJ/10⁻² cm² = 10⁵ mJ/cm²); mit dem
  Intensitätsexponenten a die wirksame Dosis D = E_ref (E/E_ref)^a t (a = 1, Vorgabe: reziprok);
- Umsatz: Kinetik erster Ordnung im verbleibenden Umsatz, dp/dt = k (p_max − p), mit einer Rate
  proportional zur Bestrahlungsstärke, k = E/D_c; Beginn, sobald die Schwellendosis D₀ erreicht
  ist (etwa ein verbrauchter Inhibitor). Bei konstantem E integriert: p = p_max (1 − e^(−k (t −
  t₀))), t₀ = D₀/E, also p = p_max (1 − e^(−(D − D₀)/D_c)) für D > D₀, sonst 0 – nur die Dosis
  zählt. Mit k = (E_ref/D_c)(E/E_ref)^a dasselbe mit der wirksamen Dosis;
- linearer freier Schrumpf linear im Umsatz: s = s_max p/p_max, s_max der Schrumpf am Ende der
  Härtung (p = p_max); als Volumenschrumpf S_V angegeben s_max = S_V/3 (kleine Dehnungen: die
  Eigendehnung −s I ändert das Volumen um −3 s).

Grenzen: keine Abschwächung in der Tiefe (die ganze Schicht erhält die Dosis der Oberfläche), keine
Sauerstoffinhibierung (außer als gleichmäßige Schwelle), keine Nachhärtung im Dunkeln, p_max
unabhängig von Intensität und Temperatur, keine Wärme von Licht und Reaktion, kein Übergang
flüssig → fest: Der vom flüssigen Zustand an gezählte Schrumpf wirkt in einem linear-elastischen
Festkörper; Verschiebungen sind brauchbar, Spannungen überschätzt. Ohne Stoffdaten des Harzes sind
D_c, D₀, p_max und s_max Platzhalter. Sollwerte: die geschlossene Form, im Test unabhängig vom
Block ausgewertet (skalares `math.exp` je Pixel, Einheiten aus mW/W und mm²/cm²). Test:
`test_curing.py`.

| Fall | Größe | Sollwert | Ergebnis |
| --- | --- | --- | --- |
| CU1 | gleiche Dosis 300 mJ/cm² bei 10, 100 und 1000 mW/cm² (D_c 150, D₀ 20 mJ/cm², p_max 0,8, s_max 1,2 %) | gleicher Umsatz und Schrumpf; geschlossene Form | 1e-12 |
| CU2 | Intensitätsexponent a = 0,5, E_ref 100 mW/cm² | wirksame Dosis E_ref (E/E_ref)^a t; bei gleichem E t härtet das schwache Licht mehr; bei E = E_ref wie reziprok | 1e-12 |
| CU3 | Karte 6 × 9 (Gauß-Fleck bis 200 mW/cm², eine Ecke dunkel), 2 s; Volumenschrumpf 3 s_max | p und s je Pixel nach der geschlossenen Form, die Karte kreuzt die Schwelle; Raster, Einheit „1“ und Hinweis des Eingangs übernommen; Bericht: Dosis min/Mittel/max, Anteil unter der Schwelle, Belichtung bis 0,95 p_max am Maximum (D₀ + D_c ln 20)/E | 1e-12 |
| CU4 | Grenzen: E = 0, t = 0, D = D₀, D = 10⁴ D_c, negatives E; Fehler | 0; 0; 0; p_max und s_max; 0; abgewiesen: Bild mit Einheit, nicht endlich, D_c = 0, p_max außerhalb (0, 1], t oder D₀ < 0, unbekannte Schrumpfart, a = 0, E_ref = 0 bei a ≠ 1 | exakt bzw. 1e-12 |
| CU5 | Quelle → `optics.detector` → `material.curing` → `display.image` | Umsatz der gleichmäßigen Bestrahlungsstärke 150 mW/cm², Einheit „1“ | 1e-6 |
| CU6 | `shrinkage` → Eingang `shrinkage` von `hpfem.thermoelastic` (Harzfilm 10 µm auf Si, Gebiet 1 mm), Executor | wie der Parameter `shrinkage` der obersten Schicht mit s aus der geschlossenen Form (s = 1,014 %); R-S1: −s d (1 + ν)/(1 − ν) | 7e-15 (Toleranz 1e-9); −211,6 nm gegen −210,7 nm, 4,5e-3 (1,2e-2, wie TE1) |

## Schrumpfkarte am gefügten Bauteil (#178, #179)

| Nr. | Fall | Sollwert | Ergebnis |
|---|---|---|---|
| BP4 | Eingang `shrinkage` von `hpfem.bonded_part`: gleichförmige Karte s = 0,01 | Hub wie mit dem Parameter `shrinkage` der Klebschicht | relativ < 1e-9 |
| BP4 | Scheibe (r < 0,25 mm) und Rest getrennt | Summe der Hübe = Hub der ganzen Karte (lineare Elastizität, Überlagerung) | relativ < 1e-9 |

## R-V1–R-V4: gefüllter Lunker in `hpfem.thermoelastic` (#187)

Ein gefüllter Hohlraum (Gas in einem Lunker oder einer Ablösung) behält seine Zellen im Netz: Wärme
mit κ und ρc der Füllung, mechanisch ein sehr weicher Festkörper (`SOFT_FILLING` = 1e-6 mal der
kleinste Modul der Schichten, ν = 0, α = 0). Epoxid 0,1 mm (κ 0,2, α 60e-6, E 3 GPa, ν 0,35,
ρc 1,8e6) auf Aluminium (κ 237, α 23e-6, E 70 GPa, ν 0,33); Luft κ 0,026 W/(m K) (Quelle `air`).
Dilatometerfall: Gauß-Fleck 1/e²-Radius 0,139 mm, 0,6 mW absorbiert, Lunker Radius 50 µm, 20 µm
hoch, Oberseite 20 µm tief, Gebiet 5 mm.

| Nr. | Fall | Sollwert | Ergebnis |
|---|---|---|---|
| R-V1 | Luftspalt 10 µm (Radius 1,5 mm, Mitte der Schicht) unter gleichmäßigem Fleck (Radius 2 mm, 10 W/m²), stationär | Zusatzerwärmung der Mitte q g (1/κ_Luft − 1/κ_Epoxid) = 3,346e-3 K (ebener Wärmewiderstand, 1D) | 3,3460e-3 K, relativ 5e-5 (Toleranz 2e-3) |
| R-V2 | Dilatometerfall, Füllung κ = 1e-7 | leerer Lunker (dasselbe Netz ohne seine Zellen) | Temperatur und Hebung relativ 7e-6 (1e-4) |
| R-V3 | Füllung mit κ und ρc der Schicht, stationär und 1 kHz | Temperatur wie ohne Lunker | relativ 3e-6 bzw. 2e-9, Phase 7e-7° (1e-4, 0,01°) |
| R-V4 | `SOFT_FILLING` 1e-6 → 1e-8 | Hebung unabhängig | relativ 6e-6 (1e-4); 1e-4 gibt 6e-4 |
| – | Dilatometerfall, Luft gegen leer (Plausibilität, kein Sollwert) | Luft nimmt der Zusatzerwärmung mehr als der Zusatzhebung: 0 < Anteil Wärme < Anteil Hebung < 1 | Zusatzerwärmung 3,25 → 1,91 K (59 %), Zusatzhebung 12,0 → 8,7 nm (72 %) |
| – | Block: Füllung als `defects`-Schlüssel `conductivity`, `heat_capacity` | im Bericht; κ < 0 und Modulation ohne ρc der Füllung abgewiesen | exakt |

## E1–E3: Faserende als ausgedehnte Quelle (#205, aus #176)

Faserende (Kernradius a, NA) in der Objektebene, 20 mm vor dem Ursprung, Vakuum; Strahlen mit
eigenem Startort (gleichverteilt im Kern) und Richtungskosinus gleichverteilt in der Scheibe NA
(Sobol verwürfelt, konzentrische Abbildung nach Shirley–Chiu); Bild = Bestrahlungsstärke aus
Treffern (`raytatouille.analysis.irradiance_map`). Leistung je Feldpunkt und Wellenlänge π.

| Nr. | Fall | Sollwert | Ergebnis |
|---|---|---|---|
| E1 | Abbildung 1:1 mit idealer Linse (f = 10 mm), a = 52,5 µm, NA 0,1, 2¹⁷ Strahlen, 64 × 64 Pixel über 0,2 mm | Top-Hat vom Radius a: Leistung π (alles kommt an), innen 1/a², außerhalb a + 2 Pixel nichts; Leistung innerhalb a − 2 Pixel = Flächenanteil | Leistung 1e-16; Mittel innen 1,8e-4 (Toleranz 1e-2), Streuung je Pixel 1,5 % bei 139 Strahlen je Pixel; Flächenanteil 1,8e-4 (1e-2) |
| E2 | Freiraum, z = 10 mm, a = 5 µm, NA 0,1, 96 × 96 Pixel über 2,4 mm | E(r) = P cos⁴θ/(π NA² z²), tan θ = r/z (aus dP = P dl dm/(π NA²), r = z s/√(1 − s²)); Rand bei z NA/√(1 − NA²) + a; Unschärfe durch den Kern ~(a/(z NA))² = 2,5e-5 | Mittel innen (r < 0,8 Rand) 2,3e-5 (5e-3), Ringe bei 0,2 und 0,7 des Rands 1,9e-4 und 2,4e-4 (1e-2); Streuung je Pixel 7 % bei 26 Strahlen je Pixel |
| E3 | E1 als Eingang `heating` von `hpfem.thermoelastic` (A = 0,65) | absorbierte Leistung A · P des Bildes | 2e-2 (hp-FEM ≥ 0.7) |
| – | knotenweise, H, Objekt im Unendlichen, NA 0 oder ≥ 1, weniger als 100 Strahlen; ohne Kernradius | abgelehnt (`exec.param`); Bild unverändert | exakt; bitgleich |

## Kette Heizung → Verformung → Interferogramm (#173, #165)

| Nr. | Fall | Sollwert | Ergebnis |
|---|---|---|---|
| CH1 | `hpfem.thermoelastic` (Epoxid 0,1 mm auf Aluminium, Gauß-Fleck 12 mW, Radius 1 mm) → Eingang `height` des Testspiegels im Michelson; vier Phasenschritte, Phase gegen den kalten Spiegel = 2 k h | Höhe des Blocks an den Kamerapixeln, Abweichung < 1 nm RMS (Abnahme #173) | 0,04 nm RMS bei 24 nm Wölbung, Maßstab 0,9988 (`tests/test_thermoelastic_chain.py`, Schranke 0,2 nm) |
