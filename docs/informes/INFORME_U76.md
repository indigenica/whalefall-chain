# INFORME U76 · W-grav con ξ = 0: la fila de acoplamiento mínimo con el integrador corregido

*2026-12-09, 01:01 (Madrid). Claude, a petición del autor. Preregistro: `docs/preregistros/ESPEC_U76.md` (commit `639974d`, antes del código). Código: `chain/u76_xi0.py`. Resultados: `results/u76_xi0.json`, modos en `results/u76/modes.jsonl`, registro en `results/u76/produce.out` (≈ 6 min con 4 hilos).*

## Veredicto: **XI0_CIERRA_FUERA_DE_BANDA**

Con acoplamiento mínimo, la capa W-grav también cierra. Lo hace con una masa un 16 % mayor, justo por encima de la banda de la capa.

| ξ | m*/m_χ | m* (GeV) | d ln Ω/d ln m | ¿En la banda [3.04, 3.67]? |
| --- | --- | --- | --- | --- |
| 1/6 (U75b) | 3.321 | 3.01×10¹⁴ | −16.2 | sí |
| 1/12 (X1) | 3.641 | 3.30×10¹⁴ | −16.9 | sí, en el borde |
| 0 (X0) | 3.842 | 3.48×10¹⁴ | −15.5 | no: un 4.7 % por encima |

- **A masa fija, ξ = 0 produce unas 11–13 veces más que ξ = 1/6** (Ω h² = 0.894 frente a 0.082 en 3.4 m_χ; 458 frente a 35 en 2.0 m_χ). La expectativa del ESPEC decía 5–10, a partir de modos sueltos.
- **Con la pendiente de −15 a −17, ese factor solo mueve m* un 16 %.** El cruce cae entre 3.7 y 4.0 m_χ, dentro de la malla ampliada, lejos del borde de 7 m_χ.

## Controles

Todos en verde, en las dos filas que encierran cada cruce (X0: 3.7 y 4.0 m_χ; X1: 3.4 y 3.7 m_χ).

| Control | Peor caso | Umbral |
| --- | --- | --- |
| 1 · Wronskiano | 1.7×10⁻⁸ | 10⁻⁶ |
| 2 · Malla de k, 48 frente a 32 | 0.02 % | 5 % |
| 3 · t_stop doble | 0.17 % | 3 % |
| 4 · Arranque en 1600 frente a 800 | 4×10⁻⁷ | 3 % |
| 5 · Ventana 0.01–6 | 0.16 % | 3 % |
| 7 · Medio período | 0.12 % | 1 % |
| 6c · Fila δ = 0, 3.1 m_χ de U75b | 0 (idéntica) | 10⁻⁶ |

## Qué significa

- **La fila S0 de U71 y de GRAVITAS-01 queda sustituida.** El «sobreproduce, Ω h² ≥ 63 hasta 4 m_χ» era el artefacto del vacío inicial. Con el vacío corregido, ξ = 0 da Ω h² = 0.064 en 4 m_χ y cierra en 3.84 m_χ.
- **ξ no es una condición para que la capa cierre.** Cualquier ξ entre 0 y 1/6 cierra con m* entre 3.3 y 3.8 m_χ. Lo que hace ξ es mover la masa un 16 % como mucho.
- **Pero ξ = 0 se sale de la banda que la capa aceptaba** (la de U71 corregida, T_eff × 1/3 a × 3). Por eso el veredicto preregistrado es `FUERA_DE_BANDA`, y la pieza sigue ELEGIDA según la lectura del §4 del ESPEC. Por el lado negativo, la tolerancia de U75 (δ ≥ −0.05) se amplía hasta al menos δ = −1/12: ξ = 1/12 aún cae dentro.

## Propuesta para el inventario (la decide el autor)

Para la pieza 13w (INVENTARIO §14 de geometric), propongo:

- **Hoy:** «ξ = 1/6 ELEGIDO, con tolerancia −0.05/+0.02».
- **Propuesta:** «ξ ELEGIDO en [0, 1/6 + 0.02]: la capa cierra en todo ese intervalo, y ξ fija m* entre 3.3 y 3.8 m_χ (3.0–3.5×10¹⁴ GeV). Con ξ ≤ 1/12, m* sale de la banda de U71 por menos del 5 %».

Con eso, ξ dejaría de contar como ajuste que hace falta para cerrar, y pasaría a ser una incertidumbre de la masa del 16 %, del orden de la que ya trae T_eff. **No cambio el contrato ni el inventario sin tu visto bueno.** Si lo apruebas:

- la condición `xi_window` de S4w pasaría a [0, 1/6 + 0.02];
- el texto de la v5 (§3.6 y el supuesto «The minimal dark layer») tendría que decirlo.

## Alcance

- **Solo la meseta de polo.** Con la suma no se ha calculado.
- **Lo que no se ha calculado:** ξ < 0, ξ > 1/6 + 0.05 y valores entre 1/12 y 1/6 − 0.05. La forma de m*(ξ) entre los tres puntos es una interpolación.

## Nota · 2026-12-09 12:21 (Madrid): el autor aprueba la propuesta de la pieza 13w

*Lo anterior no se reescribe.* El autor aprobó la propuesta el 9 de diciembre, después de ver el veredicto. Es una decisión suya sobre cómo leer el resultado, no algo que imponga la prueba: el veredicto preregistrado sigue siendo `XI0_CIERRA_FUERA_DE_BANDA`, y la lectura que fijaba el ESPEC mantenía ξ = 1/6 con la tolerancia de U75b.

- **S4w:** la condición `xi_window` pasa de [1/6 − 0.05, 1/6 + 0.02] a [0, 1/6 + 0.02]. El cálculo no cambia: m* se sigue calculando en ξ = 1/6 (3.32 m_χ). Con las dos mesetas, `check_reproduction.py` solo marca las dos entradas de `conditions` (en `s4w_gravitatoria.json` y en `dark_layers` del contrato).
- **v5:** §3.6 da los cruces con ξ = 1/12 y ξ = 0, y el supuesto abierto «The minimal dark layer» declara el intervalo. `paper_numbers_v5.py` comprueba esas frases contra `results/u76_xi0.json` (217/0). U76 entra en el manifiesto de `whalefall-chain`.
- **Geometric:** la pieza 13w se reescribe en una nota fechada del INVENTARIO (§15).
- **El intervalo de masas, corregido (revisión de Codex en la PR #131).** El «3.3–3.8 m_χ» de la propuesta valía para ξ entre 0 y 1/6. En la ventana aprobada, que llega a 1/6 + 0.02, U75b ya daba 3.19 m_χ en ese extremo. Con toda la ventana, m* va de 3.19 a 3.84 m_χ (2.9–3.5×10¹⁴ GeV): ξ mueve la masa un ~20 %, no un 16 %. El 16 % es lo que separa ξ = 0 de ξ = 1/6.
- **Sin cambios:** la condición de la meseta de polo, los dos SUPUESTOS (ℤ₂ gauge, ningún acoplo no gravitatorio) y la masa AJUSTADA. El borde superior, 1/6 + 0.02, sigue siendo el de U75b.
