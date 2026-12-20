# ESPEC_U76 · W-grav con ξ = 0: la fila de acoplamiento mínimo con el integrador corregido

*Escrito el 2026-12-09 a las 00:52 (Madrid), antes de escribir el código de esta prueba. Claude, a petición del autor (encargo del 9 de diciembre, punto 1).*

**Lo que ya se ha visto, y se declara.**
- La fila S0 (ξ = 0) de U71 y de GRAVITAS-01 («Ω h² ≥ 63 en toda la malla hasta 4 m_χ») usa un vacío inicial sin el término (6ξ − 1)a''/a y no es fiable (`INFORME_U75.md`, enmienda 1; nota en `INFORME_U71.md`).
- En la enmienda 1 de U75 se calcularon, sin archivar, modos sueltos con el integrador corregido: 2.0 y 3.4 m_χ, k/(a_end m) ∈ {0.1, 0.3, 1, 3, 5}, con δ = ξ − 1/6 = −1/6 entre otros. Con ξ = 0, esos modos dan unas 5–10 veces más |β|² que con ξ = 1/6.
- U75b (ξ = 1/6, polo): m* = 3.321 m_χ, con d ln Ω/d ln m ≈ −16 en el cruce; con δ = −0.05, m* = 3.54 m_χ.
- **Expectativa, no calculada:** si n/ρ crece un factor 5–10 a masa fija y la pendiente sigue en −12 a −16, el cruce con ξ = 0 caería entre 3.7 y 4.0 m_χ, justo encima de la banda de la capa. No se ha calculado ninguna fila entera con ξ ≠ 1/6 ± 0.05.

## 1. Para qué sirve

El inventario (geometric, INVENTARIO §14) cuenta ξ = 1/6 como pieza ELEGIDA de la capa W-grav. U76 mide dónde cierra la capa si el escalar tiene acoplamiento mínimo:
- si ξ = 0 también cierra con una masa parecida, ξ deja de ser una condición para que la capa cierre y pasa a ser un parámetro que mueve m*;
- si no cierra en la malla, o lo hace lejos, ξ ≈ 1/6 hace falta.

Una fila intermedia, ξ = 1/12, da la forma de m*(ξ) entre los dos extremos.

**Qué no hace.** No cambia el contrato ni la capa W-grav, ni las piezas del inventario: si el resultado lo sugiere, el informe propone cómo reescribir la pieza 13w y lo decide el autor. No toca la rama RP³ ni U73.

## 2. El cálculo

**Integrador:** el de la enmienda 1 de U75, `chain/u75b_proyeccion.py`, sin cambios: vacío inicial y proyección final adiabáticos de segundo orden con el término de ξ, arranque en k/(aH) = 800, malla de 32 valores de k/(a_end m) entre 0.02 y 4, integración hasta ≈ 118 oscilaciones del condensado. Conversión a abundancia con T_eff (U71b). Meseta de polo.

**Filas** (ξ = 1/6 + δ):
- **X0:** ξ = 0 (δ = −1/6);
- **X1:** ξ = 1/12 (δ = −1/12);
- masas m/m_χ ∈ {2.0, 2.4, 2.8, 3.1, 3.4, 3.7, 4.0, 4.6, 5.3, 6.0, 7.0}: las de U75 más dos por arriba, para que un cruce cerca de 4 no caiga en el borde.

**m\*:** como en U75, interpolación lineal en log Ω frente a log m entre las dos filas que encierran Ω h² = 0.12. Si Ω h² > 0.12 en toda la malla, `SIN_CRUCE_SOBRE` (m* > 7 m_χ); si Ω h² < 0.12 en toda ella, `SIN_CRUCE_BAJO`. No se amplía la malla.

## 3. Los controles

Los de U75 con la enmienda 1, en las dos filas que encierran el cruce de X0 y de X1. Si uno falla, la fila no cuenta y ese ξ queda sin m* (`CRUCE_INVALIDO`); como en U75b, no se interpola por encima de una fila marcada.

1. Wronskiano < 10⁻⁶ en todos los modos.
2. Malla de k, 48 frente a 32 puntos: < 5 % en n/ρ.
3. t_stop doble: < 3 %.
4. Arranque en 1600 frente a 800: < 3 %.
5. Ventana de k 0.01–6 frente a 0.02–4: < 3 %. Con ξ = 0 importa más, porque el término de ξ pesa en los k pequeños.
7. t_stop desplazado medio período del condensado: < 1 %.
- **6c (nuevo):** el mismo código reproduce la fila δ = 0, 3.1 m_χ de U75b (`results/u75b/modes.jsonl`) a < 10⁻⁶ en n/ρ.

## 4. Los veredictos

**La banda de la capa** es la de U75: [3.04, 3.67] m_χ con el polo.

**Para X0 (ξ = 0), con los controles en verde:**
- `XI0_CIERRA_EN_BANDA` si m*(ξ = 0) cae dentro de la banda;
- `XI0_CIERRA_FUERA_DE_BANDA` si hay cruce, pero fuera de la banda (se informa m* y su distancia a la banda);
- `XI0_SOBREPRODUCE` si Ω h² > 0.12 en toda la malla, hasta 7 m_χ;
- `XI0_INFRAPRODUCE` si Ω h² < 0.12 ya en 2.0 m_χ;
- `NO_ADMISIBLE` si falla el control 6c o los controles de las filas que encierran el cruce.

**X1 (ξ = 1/12)** se informa con su m* y el mismo estado, sin veredicto propio.

**Lectura prevista para el inventario** (la decide el autor, no esta prueba):
- con `XI0_CIERRA_EN_BANDA`, ξ no hace falta para que la capa cierre dentro de su banda: la pieza 13w pasaría de «ξ = 1/6 ELEGIDO» a «ξ libre en [0, 1/6 + 0.02], fija m* dentro de la banda»;
- con `XI0_CIERRA_FUERA_DE_BANDA`, la capa cierra con cualquier ξ entre 0 y 1/6, pero ξ mueve m* fuera de la banda: la pieza sigue ELEGIDA, y el informe da m*(ξ);
- con `XI0_SOBREPRODUCE` o `XI0_INFRAPRODUCE`, ξ ≈ 1/6 hace falta.

## 5. Después

- Informe `docs/informes/INFORME_U76.md`, nota fechada en `INFORME_U71.md` (la fila S0 recalculada) y aviso para whalefall-geometric (`tests_claude/gravitas`), que tiene la misma fila.
- El contrato no cambia salvo decisión del autor.

## 6. Reproducción

```bash
python3 -B chain/u76_xi0.py --procs 4    # -> results/u76_xi0.json, modos en results/u76/modes.jsonl
```

704 modos de producción más los controles. A partir de U75b (≈ 25 min para ≈ 4 600 modos con 4 hilos), se espera ≈ 10 min en la nube.
