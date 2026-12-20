# INFORME U75 · La capa W-grav: tolerancia en ξ, meseta de suma y cruce directo

*2026-12-08, 20:52 (Madrid). Claude, a petición del autor. Preregistro: `docs/preregistros/ESPEC_U75.md` (PR #116, fusionada antes de escribir el código). Código: `chain/u75_wgrav_capa.py`. Resultados: `results/u75_wgrav_capa.json`, y los modos uno a uno en `results/u75/modes.jsonl`. Registro de la ejecución: `results/u75/produce.out`. Ejecutado en la nube con 4 hilos: unos 22 min.*

## Veredicto: **W_GRAV_CAPA_NO_ENTRA**

Con la regla del §4, W-grav no entra todavía en el contrato.

| Fila | Resultado | Veredicto parcial |
| --- | --- | --- |
| **C**, cruce directo (polo, ξ = 1/6) | Las dos filas que encierran el cruce (3.1 y 3.4 m_χ) **fallan sus controles**. Sin ellas, la interpolación entre 2.8 y 3.7 m_χ da m* = 3.279 m_χ, un 1.9 % por debajo de 3.343. El control 6 tampoco pasa: la fila de 4.0 m_χ difiere de U71 en 6.8×10⁻⁶, con un umbral de 10⁻⁶ | `CRUCE_DESPLAZADO` |
| **A**, tolerancia en ξ | Solo hay cruce con \|δ\| ≤ 0.002. Desde \|δ\| = 0.005, Ω h² > 0.12 en toda la malla, hasta 5.3 m_χ. δ_tol = 0.002, es decir, ξ tiene que estar a menos del 1.2 % de 1/6 | `XI_FINO` |
| **B**, meseta de suma | m* = 2.851 m_χ(suma) = **1.95×10¹⁴ GeV**, un 35 % por debajo del polo y fuera de la banda [2.76, 3.33]×10¹⁴ GeV. Todos sus controles pasan | `MESETA_SENSIBLE` |

**Aunque C hubiera pasado,** el veredicto habría sido `W_GRAV_CAPA_CONDICIONADA`, no `LISTA`. A y B salen de filas que no dependen del problema de C.

## Los números

**Fila A** (polo, ξ = 1/6 + δ; masas de 2.0 a 5.3 m_χ):

| δ | Estado | m*/m_χ | Ω h² mínimo en la malla |
| --- | --- | --- | --- |
| −0.05 | SIN_CRUCE_SOBRE | — | 7.31 (2.8 m_χ) |
| −0.02 | SIN_CRUCE_SOBRE | — | 1.70 (3.1) |
| −0.01 | SIN_CRUCE_SOBRE | — | 0.553 (3.4) |
| −0.005 | SIN_CRUCE_SOBRE | — | 0.200 (3.7) |
| −0.002 | cruce | 3.450 (entre 2.8 y 3.7; 3.1 y 3.4 marcadas) | 0.059 |
| 0 | cruce | 3.279 (entre 2.8 y 3.7; 3.1 y 3.4 marcadas) | 0.0057 |
| +0.002 | cruce | 3.347 (entre 2.8 y 3.7; 3.1 y 3.4 marcadas) | 0.0225 |
| +0.005 | SIN_CRUCE_SOBRE | — | 0.149 (3.7) |
| +0.01 | SIN_CRUCE_SOBRE | — | 0.478 (3.4) |
| +0.02 | SIN_CRUCE_SOBRE | — | 1.36 (2.8) |
| +0.05 | SIN_CRUCE_SOBRE | — | 3.36 (2.0) |

Con δ ≠ 0, n/ρ deja de caer con la masa y vuelve a subir: con δ = ±0.05, de 2.8 a 5.3 m_χ crece como m². Con δ = ±0.005 el mínimo de Ω h² se queda en 0.15–0.20, por encima de 0.12 pero cerca.

**Fila B** (suma, ξ = 1/6):
- m_χ(suma) = 6.82×10¹³ GeV;
- T_eff = 1.306×10¹⁰ GeV (polo: 1.505×10¹⁰);
- el cruce está entre 2.8 m_χ (Ω h² = 0.163) y 3.1 m_χ (0.029), con d ln Ω/d ln m = −17.0;
- se integraron las mismas 118.5 oscilaciones que en el polo.

**Controles:**

| Fila | k 48/32 | t_stop doble | ventana 0.01–6 | arranque 800 | ¿Pasa? |
| --- | --- | --- | --- | --- | --- |
| polo, δ = 0, 3.1 m_χ | −0.6 % | −2.1 % | **+3.2 %** | +0.2 % | no |
| polo, δ = 0, 3.4 m_χ | −0.1 % | **−4.6 %** | **+13.4 %** | −0.1 % | no |
| polo, δ = −0.002, 3.1 / 3.4 | +0.1 / **−5.5 %** | −1.2 / +0.1 % | **+15 / +59 %** | — | no |
| polo, δ = +0.002, 3.1 / 3.4 | −1.3 / **+5.8 %** | −2.8 / **−8.3 %** | **+5.5 / +39 %** | — | no |
| suma, 2.8 m_χ | −0.3 % | −0.6 % | +0.2 % | −0.03 % | sí |
| suma, 3.1 m_χ | +0.2 % | −1.3 % | +2.3 % | −0.4 % | sí |

- **Wronskiano:** máximo de 1.9×10⁻⁸ en todos los modos; pasa.
- **Reproducción de U71:** 1.8×10⁻⁸ en 2.8 m_χ y 6.8×10⁻⁶ en 4.0 m_χ; esta última no pasa.

## Diagnóstico, hecho después de ver los resultados

*Todo esto es posterior al veredicto. No lo cambia, y se calculó con llamadas sueltas al mismo integrador (no archivadas en el JSON).*

**1. El cruce del polo choca con un suelo numérico.**
- En 3.4 m_χ, el |β_k|² de los modos con k/(a_end m) ≳ 3 queda en 2–5×10⁻¹⁶. Varía con la fase del condensado en el instante de parada (t_stop × 1.004 lo cambia en un factor 2–3).
- No cambia nada al bajar la tolerancia del integrador de 10⁻¹⁰ a 10⁻¹²: es un suelo de la proyección adiabática de primer orden al final, no del integrador.
- Como n ∝ ∫k³|β|² d ln k, ese suelo pesa en las filas donde la producción física es más pequeña. La ventana 0.01–6 añade justo el tramo más contaminado, y de ahí sale el +13 %. La fila de 4.0 m_χ, que U71 ya consideraba dudosa, está dominada por ese suelo, y por eso tampoco se reproduce a 10⁻⁶.
- **Lectura:** los controles hicieron su trabajo. El método de U71 no basta para fijar m* con la precisión de ±1 % que pedía C. Sin las marcas, la interpolación entre 3.1 y 3.4 daría ≈ 3.33 m_χ, compatible con U71b y con Codex, pero esas filas no pasan sus propios controles.

**2. La tolerancia en ξ no es un artefacto.**
- Con δ = 0.05 y 4 m_χ, el |β|² del modo k = 1 es 8.5×10⁻¹³ y no cambia más de un 3 % con t_stop × 1.004, 1.5 o 2. Con δ = 0, en el mismo modo, solo queda el suelo (2–6×10⁻¹⁶).
- Entre δ = 0.002 y 0.05, |β|² escala aproximadamente como δ² (un factor 420, frente a los 625 de δ²).
- Es producción física por el término (6ξ − 1)a''/a mientras oscila el condensado. [SUPOSICIÓN: es lo esperable de un acoplo ξRφ² con R oscilante; no lo he contrastado con la literatura.]
- Los fallos de la ventana con δ ≠ 0 dicen que esa producción se extiende más allá de k = 4: los Ω h² de la tabla A con |δ| ≥ 0.005 son, si acaso, cotas inferiores. El `XI_FINO` no se debilita.

**3. La meseta de suma es un resultado limpio.** Su cruce cae entre 2.8 y 3.1 m_χ, por encima del suelo, y todos sus controles pasan. La masa de W-grav depende de la forma del final de la inflación: 3.0×10¹⁴ GeV con el polo y 1.95×10¹⁴ GeV con la suma, con el mismo CMB (U22).

## Qué significa para las dos capas

- **El cierre gravitatorio sigue en pie:** con ξ = 1/6 y cualquiera de las dos mesetas, hay una masa que da toda la materia oscura. Pero esa masa no es una predicción robusta:
  - depende de la meseta en un 35 %;
  - exige ξ = 1/6 a mejor del 1.2 %;
  - en el polo no está fijada a ±1 % con el método actual.
- **La cuenta de piezas del documento de decisión se confirma:** ξ = 1/6 es una pieza ELEGIDA con ajuste fino (δ_tol = 0.002). No es una elección inocua.
- **La rama RP³ no cambia.**

## Qué no cambia

Ningún número de la cadena, del contrato ni de los artículos. W-grav no entra en `u_contract.py`.

## Qué haría falta para volver a intentarlo

Solo se puede hacer como enmienda fechada de `ESPEC_U75.md`, declarando que estos resultados ya se han visto. Las dos opciones son:
- una proyección final de orden adiabático más alto, o promediada sobre la fase del condensado, que baje el suelo por debajo de 10⁻¹⁸;
- o fijar los controles de C en filas por encima del suelo.

El `XI_FINO` y el `MESETA_SENSIBLE` no dependen de eso, así que el mejor resultado posible sería `W_GRAV_CAPA_CONDICIONADA`.

## Nota del 2026-12-08, 20:57 (Madrid) · Las filas con controles fallidos no dan m* (revisión de Codex, PR #120)

*Claude. Lo de arriba no se toca.*

**Qué estaba mal.** El ESPEC (§3) dice que, si falla una fila del cruce, ese δ o esa meseta se quedan sin m*. El código, en cambio, quitaba las filas marcadas y volvía a interpolar entre las vecinas (2.8 y 3.7 m_χ). Así salían los m* de 3.450, 3.279 y 3.347 m_χ para δ = −0.002, 0 y +0.002, y δ_tol = 0.002. Lo señaló Codex en su revisión.

**La corrección.** Está en `chain/u75_wgrav_capa.py`:
- esas tres filas pasan a `CRUCE_INVALIDO`, sin m*;
- la interpolación entre 2.8 y 3.7 se conserva como `crossing_exploratory`, solo informativa;
- se recalculó solo el análisis, desde los mismos modos (`results/u75/modes.jsonl`, 0 modos nuevos).

**Qué cambia:**
- **C:** `CRUCE_DESPLAZADO`, ahora porque no hay m* válido. Los 3.279 m_χ de la tabla de C son exploratorios.
- **A:** **δ_tol = 0** (antes 0.002); sigue siendo `XI_FINO`. Ningún δ ≠ 0 tiene un cruce válido. Los δ con |δ| ≥ 0.005 sobreproducen en toda la malla, igual que antes.
- **B:** no cambia: `MESETA_SENSIBLE`. Respecto al m* de U71b (3.343 m_χ del polo), la masa con la suma está un 35.8 % por debajo; el −35 % de arriba se medía contra el cruce exploratorio.
- **El veredicto global no cambia:** `W_GRAV_CAPA_NO_ENTRA`.

La frase «ξ tiene que estar a menos del 1.2 % de 1/6» de arriba se refería a δ_tol = 0.002. Con la regla del ESPEC, ningún valor de ξ distinto de 1/6 queda demostrado dentro de la banda: lo único que se puede afirmar es que con |δ| ≥ 0.005 no hay cruce.

## Enmienda 1 · 2026-12-08, 21:33 (Madrid): sin el suelo numérico, **W_GRAV_CAPA_CONDICIONADA**

*Claude. Preregistrada como enmienda 1 de `ESPEC_U75.md` (commit `ad58a1b`, antes de la producción). Los modos de prueba que se vieron antes quedan declarados allí. Código: `chain/u75b_proyeccion.py`. Resultados: `results/u75b_proyeccion.json` y `results/u75b/` (≈ 25 min con 4 hilos). Lo de arriba no se toca.*

**El método.** El vacío inicial y la proyección final pasan a ser adiabáticos de segundo orden, con el término de ξ incluido, y los modos arrancan en k/(aH) = 800. El suelo de |β|² baja de ~10⁻¹⁶ a ~10⁻¹⁸. Las filas, la conversión y las reglas son las de U75.

**El resultado:**

| Fila | Resultado | Veredicto parcial |
| --- | --- | --- |
| **C**, cruce directo | m* = **3.321 m_χ = 3.01×10¹⁴ GeV**, entre 3.1 y 3.4 m_χ (−0.7 % frente a U71b), con d ln Ω/d ln m = −16.2 | `CRUCE_CONFIRMADO` |
| **A**, tolerancia en ξ | Hay cruce para todos los δ. Dentro de la banda, de −0.05 a +0.02. δ_tol = **0.02**, el 12 % de 1/6 | `XI_MODERADO` |
| **B**, meseta de suma | m* = 2.850 m_χ(suma) = 1.94×10¹⁴ GeV, un 35 % por debajo del polo | `MESETA_SENSIBLE` |

**Veredicto global: `W_GRAV_CAPA_CONDICIONADA`.** Según el §5, la capa entra en el contrato con dos condiciones escritas:
- vale solo con la meseta de polo;
- ξ tiene que estar dentro de 1/6 − 0.05 a 1/6 + 0.02.

| δ | m*/m_χ | ¿En la banda 3.04–3.67? |
| --- | --- | --- |
| -0.050 | 3.538 | sí |
| -0.020 | 3.422 | sí |
| -0.010 | 3.375 | sí |
| -0.005 | 3.349 | sí |
| -0.002 | 3.332 | sí |
| +0.000 | 3.321 | sí |
| +0.002 | 3.309 | sí |
| +0.005 | 3.292 | sí |
| +0.010 | 3.260 | sí |
| +0.020 | 3.189 | sí |
| +0.050 | 2.708 | no |

**Controles:** todos en verde, y con mucho margen.
- **Wronskiano:** 2.0×10⁻⁸.
- **Filas que encierran los cruces (δ = 0, ±0.05 y la suma):** k 48/32 ≤ 0.07 %; t_stop doble ≤ 0.2 %; ventana 0.01–6 ≤ 0.2 %.
- **Con δ = 0 y en la suma:** arranque 1600/800 ≤ 2×10⁻⁷; medio período ≤ 0.02 %.
- **6b**, frente a U75 en 2.0, 2.4 y 2.8 m_χ: +0.14 %, +0.06 % y −0.75 %.

**Qué cambia respecto a lo de arriba:**
- **El `XI_FINO` de U75 era un artefacto.** El vacío inicial de U71 no incluye el término (6ξ − 1)a''/a. Con ξ ≠ 1/6, eso deja un |β|² plano en k, que crece con δ² y domina n por el peso k³. El «diagnóstico» 2 de arriba («no es un artefacto», estable frente a t_stop) era falso: solo descartaba la proyección final, no el vacío inicial. Con el vacío corregido, ξ = 1/6 deja de ser un ajuste fino: la tolerancia es moderada y asimétrica (con δ > 0 la masa baja más deprisa).
- **El suelo del cruce era real** y venía de la proyección final. Corregido, el cruce queda a −0.7 % de U71b y Codex, y los controles pasan.
- **La meseta de suma no cambia** (antes 1.95, ahora 1.94×10¹⁴ GeV): es la condición que de verdad pesa.

**Para U71 y GRAVITAS-01.** Su fila S0 (ξ = 0, «sobreproduce con Ω h² ≥ 63») tiene el mismo problema de vacío inicial, con δ = −1/6. En los modos de prueba de la enmienda, con el vacío corregido, S0 produce ~5–10 veces más que S1 en 2.0 y 3.4 m_χ, no miles. Eso movería su cruce hacia ~3.8–4 m_χ, dentro o cerca de la malla. No se ha recalculado. Queda una nota en `INFORME_U71.md`.

**Qué sigue (§5).** Hace falta:
- una etapa de cadena que reproduzca la fila δ = 0;
- su prueba, con `check_reproduction.py` en las dos mesetas;
- la entrada de la capa en `u_contract.py`, con las dos condiciones y las piezas SUPUESTAS (ℤ₂ gauge y ausencia de acoplos no gravitatorios);
- `make chain`;
- la enmienda del `INVENTARIO.md` de whalefall-geometric.

Va en una PR aparte.

