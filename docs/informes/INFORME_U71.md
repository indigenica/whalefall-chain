# INFORME U71 · La variante de control W-grav

*2026-12-07 (Madrid), Claude, a petición del autor. Preregistro: `docs/preregistros/ESPEC_U71.md` (commit `8197b06`, escrito antes del código). Código: `chain/u71_wgrav.py`. Resultado: `results/u71_wgrav.json`.*

## Veredicto: **W_GRAV_REPRODUCE**

Con los V₀, m_χ, Γ_χ y T_rh de la cadena, un escalar estable con acoplamiento conforme, cuya única fuente es la gravedad, da toda la materia oscura (Ω h² = 0.12) con

**m* = 2.844 m_χ = 2.58×10¹⁴ GeV.**

Reproduce el número de GRAVITAS-01 (whalefall-geometric) con una diferencia de 5×10⁻⁸.

| Especie | Resultado | Veredicto |
| --- | --- | --- |
| S1, escalar conforme | m* = 2.84 m_χ; con T_rh × 1/3 a × 3, 2.57–3.13 m_χ (2.3–2.8×10¹⁴ GeV); d ln Ω/d ln m = −11.6 | **CIERRA**, con todos los controles en verde |
| S0, escalar mínimo | Ω h² ≥ 9.6 en toda la malla (hasta 4 m_χ) | SOBREPRODUCE |
| D, fermión de Dirac | La regla da m* = 3.97 m_χ, porque la fila de 2.8 m_χ está marcada por el control de malla (5.1 %). Pero el cruce se apoya en la fila de 4 m_χ, que no tiene control y parece contaminada: su n/ρ cae solo un factor 1.6 desde 2.8 m_χ, frente al factor ~60 entre masas vecinas | CIERRA según la regla, **pero no se usa** |

**Otras comprobaciones:**
- **Frialdad:** v₀ ≈ 2×10⁻³¹.
- **Producción en el baño térmico:** Y ~ 10⁻³¹, despreciable.
- **Isocurvatura:** ninguna, porque m* ≫ 1.5 H_* = 2.6×10¹³ GeV.

## Controles (S1)

| Control | Resultado |
| --- | --- |
| Wronskiano o norma | 1.2×10⁻⁸ |
| Malla de k, 48 frente a 32 | ≤ 0.3 % |
| t_stop doble | ≤ 0.7 % |
| Arranque en 800 frente a 400 | 10⁻⁶ |
| Born vestido (1.4, 2.0 y 2.8 m_χ) | −0.15 %, −0.14 % y +0.39 % |
| m_χ frente a `s2_pole` | exacto |

En GRAVITAS-01, el control de Born falló tal como se había fijado y solo pasó tras dos correcciones del propio control. Aquí se usó ya corregido desde el ESPEC, y así se declaró.

## Qué significa

**La cosmología del nacimiento y de la inflación no depende del sector oscuro RP³.**
- Si el supuesto de calidad de m_G (`NOTA_UV_MG_MODELO.md` §7) fallara, la cadena seguiría en pie, con la misma semilla, el mismo rebote, la misma meseta y el mismo recalentamiento, y con una materia oscura gravitatoria de masa fijada por la propia cadena.
- Lo que se perdería: el sector oscuro RP³ como materia oscura y sus predicciones (la banda de m_G, la línea del triplete O(3) y la supresión de Lyα).

**Por qué W-grav no tiene sector Q.** En whalefall-geometric (COMPARATIO-01, entrada #078) se probó la variante con el sector Q y Goldstones sin masa:
- la red sobrevive hasta el desacoplo, y las cuerdas en el CMB tienen solo un 4 % de margen;
- en una de las ramas de escalado choca con ACT DR6 (ΔN_eff = 0.22);
- necesita una O(4) de más calidad que la v4.1, porque con la ruptura de Planck queda excluida (ΔN_eff ≈ 4).

No mejora a la v4.1, y por eso la variante de control es la mínima.

**Cuenta de supuestos con efecto observable** (inventario de whalefall-geometric):
- W-grav tiene uno, el rango de campo (D3).
- La v4.1 tiene tres: D3, la calidad de ε y la extrapolación de la red.

W-grav tiene menos supuestos, pero su materia oscura no deja señal y su única predicción propia es (n_s, r), que sale de la meseta.

## Alcance

- **Recalentamiento instantáneo;** con el gradual, el factor es O(1) y no se ha calculado.
- **No se estudian** el origen UV de la especie ni el de su paridad ℤ₂ (que, si es gauge, no tiene problema de calidad).
- **La v4.1 sigue siendo la línea principal.** U71 no entra en el contrato, y mencionarla en el preprint lo decide el autor.
- **Auditoría:** el integrador de U71 es una reimplementación del de GRAVITAS-01 por el mismo autor, no una auditoría independiente. En whalefall-geometric se pidió a Codex una con integrador propio (#077).

## Enmienda del 2026-12-08, 13:54 (Madrid) · La conversión a abundancia estaba mal

*Claude. Preregistrada como enmienda fechada de `ESPEC_U71.md` (commit `15d44d0`, antes del recálculo). Código: `chain/u71b_entropia.py`. Resultado: `results/u71b_entropia.json`. Lo de arriba no se toca.*

**Qué estaba mal.** Codex lo encontró en su revisión independiente (`audit/u71_wgrav_codex/`, PR #113) y lo he comprobado con un integrador propio.
- La conversión usaba Y = (n/ρ_χ)(3/4)T_rh, con T_rh = 2.286×10⁹ GeV.
- Ese T_rh es la temperatura en el punto donde la integración térmica de la cadena se detiene (ρ_χ/ρ_r = 10⁻¹⁰), no la del recalentamiento.
- Lo correcto es dividir el número comóvil por la entropía final. Equivale a usar **T_eff = 1.5047×10¹⁰ GeV** (0.94 T_Γ), y Ω h² sube un factor **6.582** a masa fija.
- La producción de los modos (n/ρ_χ) y sus controles no cambian: el integrador de Codex los reproduce a 4×10⁻⁹.
- El «recalentamiento instantáneo» del Alcance no era la causa. El factor no salía de la forma del recalentamiento, sino de qué temperatura se usaba.

**Comprobaciones del recálculo:**
- **T_eff por dos vías** (la historia térmica de la cadena y un integrador en tiempo cósmico): coinciden a 6×10⁻⁹.
- **El integrador independiente** reproduce el T_rh de la cadena en el mismo punto de parada a 1×10⁻⁹.
- **T_eff es estable:** no cambia, a 10⁻⁸, al alargar la integración ni al cambiar ρ_end por un factor 10.
- **La fila directa de Codex** en 3.338 m_χ, con 56 momentos y ventana más amplia, da Ω h² = 0.1181.

| Especie | Antes (U71) | Corregido |
| --- | --- | --- |
| S1, escalar conforme | m* = 2.844 m_χ = 2.58×10¹⁴ GeV | **m* = 3.343 m_χ = 3.03×10¹⁴ GeV**; con T_eff × 1/3 a × 3, 3.04–3.67 m_χ (2.76–3.33×10¹⁴ GeV); `CIERRA` |
| S0, escalar mínimo | SOBREPRODUCE | SOBREPRODUCE (Ω h² ≥ 63) |
| D, fermión de Dirac | CIERRA, no usado | **SOBREPRODUCE**: Ω h² = 0.76 en 4 m_χ, una fila que ya se consideraba contaminada |

**Veredicto con la regla del §4, sin moverla: `W_GRAV_CIERRA_DIFIERE`.**
- La m* corregida difiere un 17.6 % de los 2.84 m_χ archivados de GRAVITAS-01.
- La diferencia se explica entera por el mismo error de conversión, que GRAVITAS-01 también tiene. Su corrección va en whalefall-geometric, como enmienda fechada.
- El `W_GRAV_REPRODUCE` de arriba comparaba dos números desplazados por el mismo factor. Reproducía el cálculo, no la física.

**Qué sigue en pie:** el nacimiento y la inflación no dependen del sector oscuro RP³. Con los parámetros de la cadena, una especie estable producida solo por la gravedad da toda la materia oscura, ahora con **m* ≈ 3.0×10¹⁴ GeV**.

**Qué cambia:**
- La masa de referencia sube un 17.6 %.
- La banda «T_rh × 1/3 a × 3» de arriba (2.3–2.8×10¹⁴ GeV) no contenía el valor corregido. No era una cota del error de conversión.
- El fermión ya no cierra dentro de la malla.

**Otras cifras de U71 que usaban T_rh,** rehechas con la historia térmica:
- frialdad v₀ ≈ 5×10⁻³¹ (antes 2×10⁻³¹);
- producción en el baño Y ~ 4×10⁻²⁹ (antes 10⁻³¹).
- Las dos siguen siendo despreciables.

**Para el resto de la cadena.** He revisado los scripts de `chain/` y `components/` que leen `T_rh_GeV`. Ninguno lo mete en una fórmula de recalentamiento instantáneo:
- la cadena lo usa junto con su número de e-folds (`thermal.py`), y eso es correcto;
- `c46` calcula su propio T_rh instantáneo con ρ = 3Γ², que sí es el físico;
- los demás solo lo pasan o lo muestran.

Queda una cuestión de nombre: varios documentos (`RECETA_UNIVERSO.md` fila 7, `INFORME_U66.md`, `NOTA_SEMILLAS_PBH.md`) llaman «T_rh ≈ 2.3×10⁹ GeV» al recalentamiento. La temperatura física de recalentamiento de la cadena es ~1.5–1.6×10¹⁰ GeV, como ya decía `HIPOTESIS_BALLENA_5.md` (H4). Ningún resultado de la cadena cambia.

## Nota del 2026-12-08, 21:33 (Madrid) · El vacío inicial con ξ ≠ 1/6

*Claude. Lo de arriba no se toca.*

El vacío inicial de `chain/u71_wgrav.py` usa w² = k² + m²a², sin el término (6ξ − 1)a''/a. Con S1 (ξ = 1/6) ese término no existe, así que el cruce de W-grav no se ve afectado. U75b lo reproduce a −0.7 % con un integrador de segundo orden.

Con S0 (ξ = 0), en cambio, el vacío de partida no es adiabático: deja un |β|² plano en k que domina n. El «SOBREPRODUCE (Ω h² ≥ 63)» de S0 no es fiable. Con el vacío corregido, en los modos de prueba de la enmienda 1 de `ESPEC_U75.md`, S0 produce ~5–10 veces más que S1, no miles. No se ha recalculado. Ver `INFORME_U75.md`, enmienda 1.


## Nota del 2026-12-09, 01:01 (Madrid) · La fila S0 recalculada (U76)

*Lo de arriba no se toca.* Con el vacío y la proyección de segundo orden de U75b, el escalar con ξ = 0 cierra con **m\* = 3.84 m_χ = 3.48×10¹⁴ GeV**, un 16 % por encima del conforme (`INFORME_U76.md`, `XI0_CIERRA_FUERA_DE_BANDA`). El «SOBREPRODUCE (Ω h² ≥ 63)» de S0 queda sustituido: a masa fija, ξ = 0 produce unas 11–13 veces más que ξ = 1/6, no miles.
