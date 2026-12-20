# ESPEC_U75 · La capa W-grav: tolerancia en ξ, meseta de suma y cruce directo

*Escrito el 2026-12-08 a las 19:25 (Madrid), antes de escribir el código de esta prueba. Claude, a petición del autor, que eligió la estructura «en dos capas» para la materia oscura de la cadena:*
- *un tronco común (semilla, rebote, meseta, recalentamiento);*
- *dos ramas oscuras: W-grav como cierre mínimo y la RP³ de la v4.1 como extensión predictiva, condicionada a U70.*

*U73 (núcleos de cuerdas RP³) y U74 (estado inicial de Q) ya tienen número; por eso esta es U75.*

**Lo que ya se ha visto, y se declara.**
- U71 y su enmienda (`INFORME_U71.md`, `results/u71_wgrav.json`, `results/u71b_entropia.json`):
  - con la meseta de polo, el escalar con ξ = 1/6 cierra con m* = 3.343 m_χ ≈ 3.03×10¹⁴ GeV, interpolado entre las filas de 2.8 y 4 m_χ, con d ln Ω/d ln m = −11.6;
  - con ξ = 0, Ω h² ≥ 63 en toda la malla hasta 4 m_χ;
  - con T_eff × 1/3 a × 3, m* va de 3.04 a 3.67 m_χ.
- La auditoría de Codex (`audit/u71_wgrav_codex/`) calculó directamente 3.338 m_χ (Ω h² = 0.1181) con 56 momentos y la ventana 0.01–6.
- **No se ha calculado nada con ξ ≠ 0, 1/6 ni con la meseta de suma.** Tampoco se ha hecho ninguna estimación de los resultados de esta prueba.

## 1. Para qué sirve

Decide si W-grav entra en el contrato como segunda capa oscura y con qué condiciones. El documento de decisión del 8 dic señalaba tres comprobaciones pendientes:

1. **Tolerancia en ξ.** Entre ξ = 0 y ξ = 1/6, Ω cambia en más de tres órdenes de magnitud a masa fija. Hay que medir cuánto puede alejarse ξ de 1/6 sin que m* se salga de su banda. Así se sabe cuánto ajuste esconde la elección ξ = 1/6.
2. **La meseta de suma.** m* sale de la cola exponencial de la producción, y esa cola depende de la forma del final de la inflación. CI comprueba la cadena con las dos mesetas, y con `sum` no hay m*.
3. **El cruce directo.** Dentro de la cadena, m* solo está interpolado entre 2.8 y 4 m_χ.

**Qué no hace.** No cambia nada de la rama RP³: ni el contrato ni la banda de F. Tampoco estudia el origen UV de la especie, de su ℤ₂ ni de la ausencia de acoplos no gravitatorios. Esas siguen siendo piezas SUPUESTAS y se declaran como tales en el contrato.

## 2. El cálculo

**Integrador.** Se reutiliza el de U71 (`chain/u71_wgrav.py`: `scalar_beta2`, `n_over_rho` y `Background`), sin cambios en las ecuaciones:
- escalar real, u'' + [k² + m²a² + (6ξ − 1)a''/a] u = 0;
- vacío adiabático de primer orden en k/(aH) = 400;
- integración hasta el mismo número de oscilaciones del condensado que U71 (≈ 118);
- malla de 32 valores de k/(a_end m) entre 0.02 y 4.

**Conversión a abundancia.** Es la de la enmienda de U71: Y = (n/ρ_χ)(3/4) T_eff, con T_eff obtenido de la historia térmica de cada meseta por el método de `chain/u71b_entropia.py` (`t_eff_chain`), y Ω h² = 2.744×10⁸ (m/GeV) Y.

**m\*:** la masa con Ω h² = 0.12, por interpolación lineal en log Ω frente a log m entre las dos filas vecinas que encierran el cruce.

### Filas

**A. Tolerancia en ξ** (meseta de polo).
- ξ = 1/6 + δ, con δ ∈ {−0.05, −0.02, −0.01, −0.005, −0.002, 0, +0.002, +0.005, +0.01, +0.02, +0.05}.
- Masas: m/m_χ ∈ {2.0, 2.4, 2.8, 3.1, 3.4, 3.7, 4.0, 4.6, 5.3}.
- Para cada δ se calculan m*(δ) y la pendiente d ln Ω/d ln m en el cruce.
- Si Ω h² > 0.12 en toda la malla, ese δ se marca `SIN_CRUCE_SOBRE` (m* > 5.3 m_χ). Si Ω h² < 0.12 en toda la malla, `SIN_CRUCE_BAJO` (m* < 2.0 m_χ). No se amplía la malla.

**B. Meseta de suma** (ξ = 1/6).
- El potencial de 10 niveles (`components/cadena_cierre/common.py`, `Potential`), con el V₀, m_χ, Γ_χ y la historia térmica de `thermal.normalize_continuous` (la ruta de `WHALEFALL_PLATEAU=sum`).
- La inflación arranca donde el modo más largo de la malla esté a k/(aH) ≥ 800.
- Masas: las mismas de A, en unidades del m_χ de la suma.
- m* se informa en m_χ y en GeV.

**C. Cruce directo** (polo, ξ = 1/6). Es la fila δ = 0 de A, que ya tiene masas entre 2.8 y 4.0 (3.1, 3.4 y 3.7).

## 3. Los controles

Si un control falla, la fila se marca y no cuenta. Si es una fila de cruce, el δ o la meseta correspondiente queda sin m*.

1. **Wronskiano:** < 10⁻⁶ en todos los modos.
2. **Malla de k, 48 frente a 32 puntos:** < 5 % en n/ρ. Se aplica a las dos filas que encierran el cruce de δ = 0, a las de los δ extremos que tengan cruce y a las de la meseta de suma.
3. **t_stop doble:** < 3 % en n/ρ, en las mismas filas.
4. **Arranque en 800 frente a 400:** < 3 %, en las dos filas que encierran el cruce de δ = 0 y en las de la suma.
5. **Ventana de k ampliada a 0.01–6** (la de la auditoría de Codex) frente a 0.02–4: < 3 % en las mismas filas que el control 2.
6. **Reproducción de U71:** las filas de 2.8 y 4.0 m_χ con δ = 0 coinciden con `results/u71_wgrav.json` a < 10⁻⁶ en n/ρ.

El control de Born de U71 no se usa: en m ≥ 2.8 m_χ no tiene la precisión necesaria (U71 §3, punto 5). Se declara.

## 4. Los veredictos

**La banda de referencia** es la de U71 corregida, de T_eff × 1/3 a T_eff × 3: **m* ∈ [3.04, 3.67] m_χ** con el polo, es decir, [2.76, 3.33]×10¹⁴ GeV. Es la incertidumbre que la cadena ya acepta en m*, no una cota nueva.

**C, el cruce directo:**
- `CRUCE_CONFIRMADO` si m*(δ = 0) está en [3.31, 3.38] m_χ (±1 % de 3.343);
- `CRUCE_DESPLAZADO` en otro caso.

**A, la tolerancia en ξ:**
- **δ_tol por cada lado** es el mayor |δ| de la malla de ese lado tal que **todos** los δ de ese lado con |δ'| ≤ |δ| tienen cruce y m* dentro de la banda de referencia. El δ_tol global es el menor de los dos lados. Si ningún δ ≠ 0 pasa en algún lado, δ_tol = 0.
- `XI_HOLGADO` si δ_tol ≥ 0.05, es decir, el 30 % de 1/6;
- `XI_MODERADO` si 0.005 ≤ δ_tol < 0.05;
- `XI_FINO` si δ_tol < 0.005, menos del 3 % de 1/6.
- Los umbrales 0.05 y 0.005 son convenciones fijadas aquí antes de calcular. No salen de ningún cálculo de lazos. La lectura física (si ξ = 1/6 es estable bajo correcciones radiativas para una especie que solo siente la gravedad) va en el informe como discusión, no como puerta.

**B, la meseta de suma:**
- `MESETA_ROBUSTA` si existe m* con la suma y, en GeV, cae dentro de la banda de referencia del polo, [2.76, 3.33]×10¹⁴ GeV;
- `MESETA_SENSIBLE` si existe, pero fuera de esa banda;
- `MESETA_SIN_CRUCE` si no hay cruce en la malla.

**El veredicto global:**

| Condición | Veredicto | Qué pasa en el contrato |
| --- | --- | --- |
| C = `CRUCE_CONFIRMADO`, A ≠ `XI_FINO`, B = `MESETA_ROBUSTA` y los controles de las filas de cruce en verde | **W_GRAV_CAPA_LISTA** | Entra como capa con m*, su banda y las piezas SUPUESTAS declaradas |
| C = `CRUCE_CONFIRMADO` y controles en verde, pero A = `XI_FINO` o B ≠ `MESETA_ROBUSTA` | **W_GRAV_CAPA_CONDICIONADA** | Entra como capa, con la condición escrita (ξ ajustado a δ_tol, o «solo con la meseta de polo») |
| C = `CRUCE_DESPLAZADO`, o fallan los controles de δ = 0 | **W_GRAV_CAPA_NO_ENTRA** | No entra; se investiga la diferencia con U71 y con la auditoría de Codex |

## 5. Qué cambia después, según el veredicto

- **Con `LISTA` o `CONDICIONADA`:**
  - una etapa de cadena que reproduzca la fila δ = 0 (nombre provisional `chain/s4w_gravitatoria.py`), con su prueba en `make test` y `check_reproduction.py` con las dos mesetas;
  - en `chain/u_contract.py`, una entrada nueva para la capa W-grav, sin tocar las claves de la rama RP³ (`decisive_open_link`, `measured_closure` y la banda de F se siguen informando igual);
  - `make chain`, y notas fechadas en `ESTADO_ACTUAL.md` y `RECETA_UNIVERSO.md`;
  - una enmienda en `INVENTARIO.md` de whalefall-geometric con las piezas de la capa: especie escalar y ξ = 1/6 (ELEGIDOS), ℤ₂ gauge y ausencia de acoplos no gravitatorios (SUPUESTOS).
- **El preprint** no cambia por esta prueba. Si la capa entra en una v5, y cómo, lo decide el autor.

## 6. Reproducción prevista

```bash
python3 -B chain/u75_wgrav_capa.py --procs 4    # -> results/u75_wgrav_capa.json
```

Calculado a partir de los tiempos de U71, se espera ≈ 1–1.5 h con 4 hilos en la nube. Cabe en una sesión. Se lanza con `nohup` y escribe el progreso en `results/u75_produce.out`.

## Enmienda 1 · 2026-12-08, 21:06 (Madrid): el suelo numérico de los modos

*Claude, a petición del autor, que eligió «enmienda y repetir» después de ver U75 (`INFORME_U75.md`, veredicto `W_GRAV_CAPA_NO_ENTRA`). Se escribe antes de la producción nueva. Lo de arriba no se toca.*

**Lo que ya se ha visto, y se declara.** Además de U75 completa, se calcularon modos sueltos de prueba con el integrador nuevo (sin archivar): 3.4 m_χ con k/(a_end m) ∈ {0.3, 1, 3, 5}, y 2.0 y 3.4 m_χ con k ∈ {0.1, 0.3, 1, 3, 5} y δ ∈ {0, 0.005, ±0.05, −1/6}. Muestran tres cosas:

1. **La proyección final de primer orden depende de la fase del condensado.** Da un suelo |β|² ~ 10⁻¹⁶ que cambia un factor 2–10 con t_stop × 1.004. Con la proyección adiabática de segundo orden, ese suelo desaparece: en k = 3–5 queda en ~3×10⁻¹⁷, sin depender de la fase.
2. **El vacío inicial de primer orden en k/(aH) = 400 deja ~3×10⁻¹⁷.** En 800 baja a ~10⁻¹⁸.
3. **El vacío inicial de U71 y U75 no incluye el término (6ξ − 1)a''/a.** Con ξ ≠ 1/6, eso deja un |β|² plano en k, de ≈ (3δ/(2·400²))² (5×10⁻¹⁴ con δ = 0.05), que con el peso k³ domina n.
   - El `XI_FINO` de U75 venía de ahí, y no de producción física. Lo que el informe llamaba «estable frente a t_stop» solo descartaba la causa 1.
   - Con el vacío corregido, la dependencia en ξ de los modos de prueba es suave: un factor ~0.15–3 entre δ = +0.05 y −0.05.

   Esto afecta también a la fila S0 (ξ = 0) de U71 y de GRAVITAS-01. Esa fila no forma parte de U75: se señala en el informe y no se recalcula aquí.

**El método nuevo** (`chain/u75b_proyeccion.py`). Las ecuaciones de los modos, las filas, la conversión a abundancia y las reglas de veredicto de §2–§4 no cambian.

- **Vacío inicial y proyección final, de segundo orden:**
  - Ω² = w² − w''/(2w) + 3w'²/(4w²), en tiempo conforme;
  - w incluye el término (6ξ − 1)a''/a;
  - w', w'' y Ω' se toman por diferencias centradas a lo largo del fondo, con paso 10⁻²/m.
- **Arranque en k/(aH) = 800.**
- **Se recalculan todas las filas de A, B y C** con el método nuevo, y en `results/u75b/modes.jsonl`. Los resultados de U75 se conservan.

**Controles.** Los 1, 2, 3 y 5 de §3 no cambian. Los demás quedan así:

- **4.** Arranque en 1600 frente a 800: < 3 %.
- **6.** La reproducción exacta de U71 ya no aplica, porque el método cambia. Se sustituye por **6b**: con δ = 0, las filas de 2.0, 2.4 y 2.8 m_χ coinciden con las de U75 a < 1 % en n/ρ. Son filas por encima del suelo, donde el cambio de método no debe notarse.
- **7 (nuevo).** t_stop desplazado medio período del condensado: < 1 % en n/ρ, en las dos filas que encierran el cruce de δ = 0. Comprueba que la proyección ya no depende de la fase.

**Las reglas de §4 no cambian:** ni las bandas, ni los umbrales de δ_tol, ni la tabla del veredicto global. Si una fila de cruce falla un control, ese δ o esa meseta se quedan sin m*, como corrigió la revisión de Codex en U75.
