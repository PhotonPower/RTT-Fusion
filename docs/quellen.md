# Quellen

| Kürzel | Quelle | Status | Verwendet für |
| --- | --- | --- | --- |
| byrnes | S. J. Byrnes, „Multilayer optical calculations“, arXiv:1603.02720v5 | von Raytatouille übernommen (dort Volltext geprüft) | Fresnel Convention A |
| fg-conv | FourierGrating `docs/conventions.md`, `src/physics/incidence.cpp`, `src/physics/efficiency.cpp` (Commit `959c93b`; bis `b3e2c31` unverändert) | gelesen | Umrechnung im FourierGrating-Adapter |
| bwpm | BWPM `bwpm.adapter` (Commit auf `main`, B4e) | gelesen | Querprobe, BWPM-Adapter |
| rtt-adr0025 | Raytatouille ADR 0025 „Gitter als Phasenschicht“ und `tests/reference/m4/grating_transmission.rtt.json` (Commit `708b6dd`) | gelesen | Pilot K1: Ordnungen, Effizienz, Bench |
| bohren-huffman | C. F. Bohren, D. R. Huffman, Absorption and Scattering of Light by Small Particles, Wiley (1983), Kap. 4 | Standardformeln (a_n, b_n, S1, S2, Q_ext), unabhängig nachgerechnet gegen CliffordBem | Mie-Referenz `tests/mie_reference.py` |
| cbem | CliffordBem `docs/python.md`, `docs/results_beams.md` (Commit `41e64e6`) | gelesen | Adapter, Richards-Wolf-Strahl |
| sbem | SpeckleBem `docs/06_conventions.md`, `docs/10_python_api.md` (Commit `4f04efe`) | gelesen | SpeckleBem-Adapter |
| ft-adr0004 | Fieldtracing ADR 0004 „Feldamplitude aus Raytatouilles leistungsnormierter PRT-Matrix und Gewicht“, `rtt_bridge.py`, `mesh.py`, `chain.plan_propagation` (Commit `6da9983`; Debye-Träger aus #79: `ea6da7b`) | gelesen | R18: Strahlen → Feld, Ausbreitung auf H-Bändern |
| richards-wolf | B. Richards, E. Wolf, „Electromagnetic diffraction in optical systems II“, Proc. R. Soc. A 253, 358 (1959); als Bessel-Integral in Fieldtracing `focus.richards_wolf` (Commit `6da9983`) | Formel aus Fieldtracing übernommen (dort gegen die Arbeit geprüft); Originalarbeit hier nicht gelesen | W13: Fokus der aplanatischen Linse |
| gauss-beam | Gauß-Strahl w(z) = w₀ sqrt(1 + (z/z_R)²), z_R = π w₀²/λ, I = I₀ (w₀/w)² exp(−2r²/w²) | Standardformel | W14, W15 |
| dipole-field | J. D. Jackson, Classical Electrodynamics, 3. Aufl., Wiley (1999), Abschn. 9.2 (Felder eines oszillierenden elektrischen Dipols: Fernfeld k²(n × p) × n e^(ikr)/r und Nahfeldterme [3n(n·p) − p](1/r³ − ik/r²) e^(ikr), Gauß-Einheiten) | Standardformeln | W85 |
| gauss-spectrum | Winkelspektrum des paraxialen Gauß-Strahls: Fourier-Transformierte von exp(−ρ²/w₀²) ist w₀²/(4π)·exp(−κ²w₀²/4) (Konvention E = ∫ Ẽ e^(iκ·ρ) d²κ), Fresnel-Propagator exp(−iκ²z/(2k)); stationäre Phase gegen das exakte Gauß-Integral mit komplexer Breite 1/w² − ik/(2R): Vorfaktor 1/(1 + i z_R/z) | Standardformeln, im Test hergeleitet | W76 |
| ft-pft | Fieldtracing `pft.py` (punktweise Fourier-Transformation, Paper Gl. pft_final; inverse über die Legendre-Transformation), `GridlessField.pft`/`inverse_pft`, Auswahlregel 1/F ≤ ε (`selection.py`) (Commit `ea6da7b`) | gelesen | R30a: H ↔ S |
| rtt-paraboloid | Raytatouille `tests/reference/m6/paraboloid_f50.rtt.json` (MIT, Commit `61d1e9c`), kopiert nach `tests/data/paraboloid_f50.rtt.json` | übernommen | W17: Fokus eines Paraboloids (Airy) |
| airy | Airy-Muster [2 J₁(v)/v]², v = k NA r, Spitze P π NA²/λ² | Standardformel | W17 |
| raman-nath | Dünnes Phasengitter: e^{iφ₀ sin Kx} = Σ J_m(φ₀) e^{imKx} (Jacobi–Anger), Beugungseffizienzen J_m(φ₀)² | Standardformel | W23 |
| rtt-ideal-lens | Raytatouille ADR 0031 (ideale Linse: kollineare Abbildung, OPL exakt für die Auslegungs-Konjugierte `object_distance`), `docs/architecture.md` | gelesen | Testsystem `linnik_mini`, Grenze bei großen Winkeln (nicht aplanatisch) |
| rtt-michelson | Raytatouille `tests/reference/m0/michelson.rtt.json` (MIT), kopiert nach `tests/data/michelson.rtt.json` | übernommen | Pilot W9 über das Raytatouille-Backend |
| min-acyclic-automaton | J. Daciuk, S. Mihov, B. W. Watson, R. E. Watson: Incremental construction of minimal acyclic finite-state automata, Computational Linguistics 26 (2000) 3–16 – Zusammenlegen der Zustände eines Präfixbaums mit gleicher Restsprache ergibt den minimalen Automaten, der genau die Wortmenge annimmt | Standardverfahren | `topology.unroll` (R24) |
| rtt-ghost-plates | Raytatouille `tests/reference/m4/ghost_plates.rtt.json` (MIT), kopiert nach `tests/data/ghost_plates.rtt.json`; Geister zweier Platten, ρ = Produkt der Fresnel-Reflexionsgrade | übernommen | W52 |
| airy-stokes | Born/Wolf, Principles of Optics, 7. Aufl., Abschn. 1.5 (Fresnel-Formeln) und 7.6.1 (Mehrstrahlinterferenz an der Platte, Airy); Stokes-Beziehungen r′ = −r, t t′ = 1 − r² (verlustfrei); verlustfreier reziproker Vierpol: S unitär und symmetrisch | Standardformeln | W50, W51, W83 |
| rtt-reference-s1 | Raytatouille `tests/reference/m0/feature_tour.rtt.json`, `m4/calcite_walkoff.rtt.json`, `m3/fresnel_bk7.rtt.json`, `m4/ghost_singlet.rtt.json` (MIT), kopiert nach `tests/data/raytatouille/` | übernommen | W57, W52b |
| hpfem | hp-FEM `docs/python.md` (Gitter, Konventionen), `python/hpfem/grating.py` (`jones`, Commit `dce07d5`) | gelesen | hp-FEM-Adapter |
| born-wolf-tir | Born/Wolf, Principles of Optics, 7. Aufl., Abschn. 1.5.4 (Totalreflexion: Phasensprünge δ_s, δ_p, tan(δ/2) = cos θ sqrt(sin²θ − n²)/sin²θ mit n = n₂/n₁; Fresnel-Rhombus: zwei Reflexionen bei 54,6° in Glas n = 1,51 geben 90°) | Standardformeln | W87 |
| walter-ggx | B. Walter, S. R. Marschner, H. Li, K. E. Torrance: Microfacet models for refraction through rough surfaces, EGSR 2007 – GGX-Verteilung D(h) = α²/(π (cos²θ_h (α² − 1) + 1)²), Smith-Abschattung G₁(v) = 2 cos θ_v / (cos θ_v + sqrt(α² + (1 − α²) cos²θ_v)), f = F D G₁(o) G₁(i) / (4 cos θ_o cos θ_i), dω_o = 4 (o·h) dω_h | Standardformeln | `material.ggx_conductor` (R36) |
| schlick | C. Schlick: An inexpensive BRDF model for physically-based rendering, Computer Graphics Forum 13 (1994) 233–246 – F(θ) ≈ F₀ + (1 − F₀)(1 − cos θ)⁵ | Standardformel | `material.ggx_conductor` (R36) |
