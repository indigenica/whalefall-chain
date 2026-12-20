# ESPEC U74 · El estado inicial de Q desde el vacío canónico de la inflación

*Escrito el 2026-12-08 21:01 (Madrid), antes de ejecutar ninguna fila de U74. Sustituye al borrador del 8 de diciembre (`/mnt/project-files/borradores/ESPEC_U74_borrador.md`, que no se ejecutó). Este ESPEC lo corrige con el código original de `q_bridge`, que el borrador no tenía.*

## 0. Lo que ya se conoce y se declara

- **`q_bridge`** (cadena de cierre, 4 de octubre). El código original es `src/q_bridge.py`, con sha256 `aa4c17d6…`, idéntico al del `campaign_manifest.json`. Se copia, sin cambios, a `components/cadena_cierre/q_bridge_original.py`, junto con `c32c_scars_mechanism.py` (sha256 `1fe71b3c…`). Usa la etapa lineal de `action/vendor/c32b_scars_kibble.py` (sha256 `a1edae07…`, idéntico).
  - **Fondo.** La meseta `sum` (`Potential` con L = 10), con `thermal.json`.
  - **Mapa de unidades.** S = √(−MT2)/(0,30·√(V*/3)) = 0,8432, que fija μ = 0,30 H_*.
  - **Masa.** m²_eff = ξR + MT2, con ξ = 0,25, R = 4V − χ̇² y MT2 = −0,019416 (unidades de código).
  - **Modos.** Arrancan **al final de la inflación** en el vacío adiabático, con u_k = ε/√(2ω_k), ω_k = √(k² + m²_eff(0)) y **ε = 10⁻³**. La rejilla en k llega hasta k_max = 4.
  - **El cambio a la malla** ocurre cuando la varianza de banda, σ² = 9∫k²|u_k|²dk/(2π²) con k ≤ k_max, llega a 0,01.
  - Eso da a_switch = 10,727, es decir, **N_sw = 2,3727** e-folds tras ε_H = 1. Es el N_Q que lee `chain/receta_universo.py`.
- **Corrección del borrador.** N_sw **sí depende de ε**, a través del umbral de varianza. La sospecha S1 del borrador (que no dependía) era errónea.
- **A4b** (explorador, externo, en `docs/REVISION_20261108.md`). Con el vacío canónico preparado durante la inflación, la transferencia llega a **2,11** e-folds, frente a 2,41. No conozco su código.
- **La normalización ya está en la cadena, sin decirlo.** `components/cadena_cierre/thermal.py` define F = 57,735/√0,0809 · μ. Con μ_código = √(−MT2), eso da F/E_código = √(2 Z_Q) = 28,28, donde E_código es la unidad de energía del código (E_código = μ/μ_código).
  - Es decir, el término cinético físico de Q es (Z_Q/2) E_código⁴ (∂_código Q)². La acción en unidades de código tiene entonces coeficiente 1 (ħ = 1).
  - **Por tanto, el vacío canónico de cada componente sin traza de D = Q − X₀I es u_k = 1/√(2 Z_Q a³ ω_k): ε_can = 1/√Z_Q = 0,05.** No entra ningún número nuevo: Z_Q, μ y F son los que la cadena ya usa.
- **Lo que he visto antes de escribir esto.** El código y el JSON de `q_bridge`, su log, `thermal.json` y `thermal_pole.json`. No he integrado ningún modo.

## 1. La pregunta

Sustituyamos ε = 10⁻³ por el vacío canónico de Q, preparado durante la inflación con la normalización que la cadena ya implica. ¿Queda N_Q fijado sin una elección a mano que pese tanto como la que se quita? ¿Cuánto se mueve N_Q?

## 2. Modelo

- **El fondo.** Es la integración de `q_bridge` (`make_background`), reimplementada en `chain/u74_q_vacio.py`. Va desde χ_* (el pivote) hasta ε_H = 1 y luego, con Γ, a través del recalentamiento. Se integra en las dos mesetas:
  - **polo**, con `thermal_pole.json` y el potencial de polo de la cadena, que es la opción por defecto desde U26;
  - **sum**, con `thermal.json` y `Potential`, para reproducir `q_bridge`.
- **Los modos.** Son los nueve modos sin traza, independientes a orden cuadrático, con la ecuación de `c32b`: ü + 3Hu̇ + (k²/a² + ξR + MT2)u = 0, en tiempo de código.
  - **Vacío canónico.** Cada modo k arranca **durante la inflación**, cuando k/(aH) = K_ini (nominal 100), en el vacío adiabático u = 1/√(2 Z_Q a³ ω), con u̇ = (−iω − (3/2)H)u.
  - **El de `q_bridge`.** Arranca al final de la inflación, con ε.
- **El observable N_Q.** Es la primera N tras ε_H = 1 con σ²(k ≤ k_max) = 0,01, que es la definición de `q_bridge`.
  - También se registran k_pico, L_c/r_H y σ² del vacío en N = 0. Este último es la parte de vacío ultravioleta, que con ε_can deja de ser despreciable: es la razón de las filas V3.

## 3. Filas

| Fila | Meseta | Estado inicial | k_max | Para qué |
|---|---|---|---|---|
| R0 | sum | ε = 10⁻³ al final de la inflación | 4 | reproducir `q_bridge` |
| R0p | polo | ε = 10⁻³ al final de la inflación | 4 | efecto de la meseta sola |
| **V1** | **polo** | **vacío canónico, K_ini = 100** | **4** | **nominal: el N_Q que heredaría la receta** |
| V1s | sum | vacío canónico, K_ini = 100 | 4 | atribución: ΔN = N(V1s) − N(R0), con el mismo fondo |
| V2 | polo | vacío canónico, K_ini = 300 | 4 | inicio de los modos |
| V3a | polo | vacío canónico | 2 | corte ultravioleta |
| V3b | polo | vacío canónico | 8 | corte ultravioleta |
| V3c | polo | vacío canónico | k ≤ 2·a·√(−MT2), dinámico (el doble del borde taquiónico) | corte ultravioleta físico |
| V6 | polo | ε_can = 0,05 en el vacío adiabático **al final** de la inflación (sin historia) | 4 | informativa: ¿importa la historia inflacionaria? |
| N1 | polo | V1 con rtol/10 y la rejilla en k al doble | 4 | convergencia |
| L | polo | V1 → retículo 24³, caja de 1,5 L_c, semillas 3203 y 3204, con el `lattice` de `q_bridge` sin cambios | — | informativa: ¿se ordena? |

## 4. Puertas

- **G0 · reproducción.** R0 da N_sw = 2,3727 ± 0,005 y a_switch = 10,727 ± 0,05.
- **G1 · vacío analítico.** Un modo sin masa en de Sitter exacto (H constante, mismo integrador) se congela en k³|u|²/(2π²) = H²/(4π² Z_Q), con error < 1 %.
- **G2 · convergencia.** |N_Q(N1) − N_Q(V1)| < 0,01.
- **G3 · finitud.** Todas las filas llegan al umbral antes de t = 400 (código), como en `c32b`.

Si falla alguna, el resultado es **INCONCLUSO**.

## 5. Veredicto

ΔN = N_Q(V1s) − N_Q(R0) es el cambio que produce el vacío, con el fondo fijo. s = max |N_Q(X) − N_Q(V1)| para X en {V2, V3a, V3b, V3c}, es decir, lo que mueven las elecciones a mano que quedan.

- **SUSTITUYE**: s ≤ 0,10 e-folds.
- **SUSTITUYE CON DEPENDENCIA**: 0,10 < s ≤ |ΔN|.
- **NO SUSTITUYE**: s > max(|ΔN|, 0,10). Se habría cambiado ε por un corte ultravioleta o un instante de arranque igual de arbitrario.

**Informativas, sin veredicto:**
- N_Q(R0p) − N_Q(R0), el efecto de la meseta;
- V6;
- la comparación con A4b, |N_Q(V1s) − 2,11| y |N_Q(V1) − 2,11|;
- la fila L: la fracción ordenada ≥ 0,9 dentro de T = 60 y t_order.

## 6. Qué cambia en la cadena (solo con SUSTITUYE o SUSTITUYE CON DEPENDENCIA)

- `results/u74/U74_RESULT.json`. `data/cadena_cierre/q_bridge.json` no se toca.
- `chain/receta_universo.py` toma N_Q de U74 (V1) y conserva el de `q_bridge` como referencia.
  - Se comprueba que `paper_numbers_v3/v4` siguen con 0 fallos.
  - Se ejecuta `make chain` y `check_reproduction.py` en las dos mesetas.
- `chain/u_contract.py`: en la conexión χ → Q, «normalización heredada» pasa a «vacío canónico (U74)», con el veredicto.
- `INFORME_U74.md`, una nota fechada en `RECETA_UNIVERSO.md` §6, `CHANGELOG.md` y el índice de preregistros.

## 7. Lo que U74 no cubre

- La backreaction de Q (que sigue siendo espectador).
- La densidad de la red al nacer y su memoria (U67c, A4k).
- La normalización cinética **derivada** desde la acción común: U74 usa la que la cadena ya implica en `thermal.py` y la hace explícita, pero no la deriva.
- La parte no lineal (U72, U73).

## 8. Suposiciones

- **S1.** La identificación F = √(2Z_Q)·E_código de `thermal.py` es la normalización cinética de Q. Si el factor de `thermal.py` tuviera otro origen, ε_can cambiaría por un factor O(1).
- **S2.** Q es espectador, como en `q_bridge`.
- **S3.** El fondo de polo se integra con la misma receta que `make_background`, cambiando solo el potencial y las entradas de `thermal_pole.json`.
- **S4.** El arranque adiabático a K_ini = 100 representa el vacío de Bunch–Davies. Para modos pesados (m²/H² = 2,91 durante la inflación) el adiabático es el natural, y V2 lo comprueba.
