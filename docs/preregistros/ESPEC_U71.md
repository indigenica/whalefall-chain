# ESPEC_U71 · La variante de control W-grav: materia oscura solo gravitatoria con los parámetros de la cadena

*Escrito el 2026-12-07 a las 21:18 (Madrid), antes de escribir el código de esta prueba. A petición del autor.*

**Lo que ya se ha visto, y se declara.** El resultado se calculó fuera de este repositorio, en `indigenica/whalefall-geometric` (GRAVITAS-01: `tests_claude/gravitas/`, ficha previa en el commit `6c10562`, resultado en `8617812`, entrada #077 de su INTERCAMBIO).
- Con la meseta de polo de la cadena, un escalar estable con acoplamiento conforme da Ω h² = 0.12 con m* = 2.84 m_χ.
- Con acoplamiento mínimo sobreproduce hasta 4 m_χ, y el fermión de Dirac quedó sin concluir.
- Su control de Born falló tal como se fijó y pasó solo tras dos correcciones del propio control: restar el vestido adiabático de los extremos y arrancar en k/(aH) = 400.

**Esta prueba no es ciega.** Reimplementa el cálculo dentro de la cadena, con los números de `u22_pole.s2_pole` en lugar de constantes copiadas, y comprueba que se reproduce. Ya incluye las correcciones del control de Born, y así se dice.

## 1. Para qué sirve

**La variante W-grav:** la cadena hasta el recalentamiento sin cambios (semilla, rebote, meseta de polo, recalentamiento con Γ_χ), y una materia oscura que no es un Goldstone. Es una especie estable, protegida por una paridad ℤ₂ gauge, cuya única fuente es la gravedad.

**Qué afirma, si pasa:** que la cosmología del nacimiento y de la inflación **no depende** del sector oscuro RP³. Si el supuesto de calidad de m_G (`NOTA_UV_MG_MODELO.md` §7) fallara, la cadena seguiría en pie con materia oscura gravitatoria; solo se perdería el sector oscuro RP³ y sus predicciones.

**Qué no afirma:**
- No sustituye a la v4.1, que sigue siendo la línea principal.
- No dice nada del sector Q, que en W-grav no existe. La variante intermedia, con Q sin masa, se descartó en COMPARATIO-01 (whalefall-geometric, entrada #078): necesita una O(4) de más calidad que la v4.1.

## 2. El cálculo

- **Fondo:** `u22_pole.s2_pole(C_FIT)`, con V₀, m_χ, Γ_χ y T_rh de la cadena; χ canónico. Inflación desde χ = 3 hasta ε_H = 1, y luego 118 oscilaciones del condensado, sin desintegración (Γ_χ ≪ H en ese tramo).
- **Especies:**
  - **S1:** escalar real, ξ = 1/6;
  - **S0:** escalar real, ξ = 0;
  - **D:** fermión de Dirac, contando partícula y antipartícula.
- **Masas:** m/m_χ ∈ {0.3, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0}.
- **Modos:** coeficientes de Bogoliubov, desde el vacío adiabático de primer orden en k/(aH) = 400 hasta la era de materia del condensado. Malla de 32 valores de k/(a_end m) entre 0.02 y 4. Salida: n/ρ_χ.
- **Abundancia,** con recalentamiento instantáneo:
  - Y = (n/ρ_χ)(3/4)T_rh;
  - Ω h² = 2.744×10⁸ (m/GeV) Y.
- **m*:** la masa con Ω h² = 0.12, por interpolación en log Ω frente a log m. Tiene que caer dentro de la malla y cumplir m* ≥ 1.5 H_* (sin isocurvatura de una especie ligera). Se informa también con T_rh × 1/3 y × 3.
- **Frialdad:** v₀ ≈ a_end/a₀, con umbral 10⁻⁸.
- **Producción en el baño:** estimación Y ~ 1.9×10⁻⁴ (T_rh/M_Pl)³.

## 3. Los controles

Si uno falla, la fila se marca y no cuenta.

1. Wronskiano o norma: < 10⁻⁶.
2. Malla de k, 48 frente a 32 puntos, en 0.7, 1.4 y 2.8 m_χ: < 5 %.
3. t_stop doble, en las mismas masas: < 3 %.
4. Arranque en 800 frente a 400, en 1.4 m_χ: < 3 %.
5. **Born vestido, ya corregido:** arranca en 400 y resta los términos de frontera. Para S1 en 1.4, 2.0 y 2.8 m_χ, el número n/ρ tiene que coincidir a < 2 %. En 4 m_χ se sabe que el Born no alcanza, así que esa fila no se compara.
6. El m_χ del fondo coincide con el de `s2_pole` a < 10⁻⁶.

## 4. El veredicto

Por especie, igual que GRAVITAS-01:
- `CIERRA` si hay una m* admisible con la T_rh central;
- `SOBREPRODUCE` si Ω h² > 0.12 en toda la malla;
- `INFRAPRODUCE` si Ω h² < 0.12 en toda la malla;
- `NO_ADMISIBLE` si hay cruce pero no cumple las condiciones.

| Condición | Veredicto global |
| --- | --- |
| S1 `CIERRA` y su m* coincide con la de GRAVITAS-01 (2.84 m_χ) a < 2 % | **W_GRAV_REPRODUCE** |
| S1 `CIERRA`, pero su m* difiere más de un 2 % | **W_GRAV_CIERRA_DIFIERE** (se investiga la diferencia) |
| S1 no `CIERRA` | **W_GRAV_NO_REPRODUCE** |

## 5. Qué no cambia

Ningún número de la cadena, del contrato ni de los artículos. U71 no entra en el contrato, que registra los veredictos de la cadena: esta es una variante de control. Mencionarla en el preprint lo decide el autor.

## Enmienda del 2026-12-08, 13:51 (Madrid) · La conversión a abundancia

*Escrita por Claude antes de ejecutar el recálculo. Lo de arriba no se toca.*

**El error.** El §2 convierte con Y = (n/ρ_χ)(3/4)T_rh, y T_rh = 2.286×10⁹ GeV. Ese número (`T_rh_GeV` de `s2_pole`, que es `T_final_GeV` de `components/cadena_cierre/thermal.py`) **no es la temperatura de recalentamiento**. Es la temperatura en el punto donde la integración se detiene, cuando ρ_χ/ρ_r = 10⁻¹⁰. A la cadena le sirve porque lo usa junto con su número de e-folds, pero en la fórmula instantánea subestima Y. Lo encontró Codex en `audit/u71_wgrav_codex/` (PR #113). Antes de escribir esto ya he visto su resultado: factor 6.58 y m* ≈ 3.34 m_χ. También he visto mi propia comprobación con otro integrador, en tiempo cósmico: T_eff = 1.5047×10¹⁰ GeV, independiente del punto de parada y de ρ_end.

**La corrección.** El número comóvil se conserva desde que se congela la producción, así que Y = (n/ρ_χ)·ρ_χ,i(a_i/a_f)³/s_f, con ρ_χ,i extrapolado sin desintegración. Equivale a cambiar T_rh por

T_eff = T_f · ρ_χ,i (a_i/a_f)³ / ρ_r,f.

Con g* constante, no depende del punto final.

**Qué se recalcula** (`chain/u71b_entropia.py` → `results/u71b_entropia.json`, sin repetir los modos):
- **T_eff por dos vías:**
  - a partir de la historia térmica de la cadena (`thermal_history` de `s2_pole`);
  - con un integrador independiente en tiempo cósmico.
  - Tienen que coincidir a < 10⁻⁴.
- **Abundancias:** Ω h² de cada fila archivada de `results/u71_wgrav.json`, multiplicada por T_eff/T_rh. Las filas marcadas por los controles siguen sin contar.
- **m*:** la misma regla del §2, también con T_eff × 1/3 y × 3.

**El veredicto, sin mover la regla del §4.** Se compara la m* corregida con los 2.84 m_χ de GRAVITAS-01 tal como está archivado. Si difiere más de un 2 %, el veredicto es **W_GRAV_CIERRA_DIFIERE**. El ESPEC pide entonces investigar la diferencia; aquí ya se conoce: GRAVITAS-01 usa la misma conversión y tendrá su propia enmienda en whalefall-geometric. Se informa además, sin veredicto, si la m* corregida coincide a < 2 % con la de GRAVITAS-01 corregida por el mismo factor.

**Lo que no cambia:** la producción (n/ρ_χ), los controles de los modos y todos los números de la cadena.

## Nota del 2026-12-13, 19:37 (Madrid) · La hora de la cabecera está en UTC

La cabecera dice «2026-12-07 a las 21:18 (Madrid)», pero esa hora es UTC: el commit del preregistro (`8197b06`) es de las 22:19 (+01:00), es decir, las 21:19 UTC. La hora de Madrid es **22:18**. El orden no cambia: el preregistro se escribió y se subió antes del código y del resultado (`556c090`, 22:30 de Madrid). La cabecera no se reescribe. Lo encontró el repaso de whalefall-geometric (geometric#8).
