# INFORME U74 · El estado inicial de Q desde el vacío canónico de la inflación

*2026-12-08 21:17 (Madrid). Preregistro: [`ESPEC_U74.md`](../preregistros/ESPEC_U74.md), congelado a las 21:01, antes de ejecutar nada. Código: `chain/u74_q_vacio.py`. Resultado: `results/u74/U74_RESULT.json` (registro de ejecución: `results/u74/produce.out`). Unos 12 minutos en la nube.*

## Resultado

**SUSTITUYE.** Pasan las puertas G0–G3.
- **El momento en que Q se ordena** es N_Q = **2,11 e-folds** tras ε_H = 1, con la meseta de polo, frente al 2,37 del ε = 10⁻³ heredado.
- **Con el fondo fijo, el vacío adelanta la ordenación** en ΔN = −0,30 e-folds.
- **Las elecciones a mano que quedan** (el instante de arranque de los modos y el corte ultravioleta de la varianza) mueven N_Q como mucho **s = 0,0012 e-folds**, muy por debajo del umbral de 0,10.

El número a mano desaparece sin que otro ocupe su lugar.

## Qué se ha hecho

- **El código original de `q_bridge`** estaba en la máquina del autor. Ahora está copiado sin cambios en `components/cadena_cierre/`, con su procedencia.
  - Al leerlo se ve que el cambio a la malla ocurre cuando la varianza de los modos llega a 0,01. **Así que N_Q sí depende de ε**, y la sospecha del borrador de que no dependía era errónea.
- **La normalización del vacío no es nueva.** `thermal.py` ya fija F = √(2Z_Q)·E_código. Eso implica que cada modo sin traza de Q tiene el vacío u = 1/√(2Z_Q a³ω), es decir, ε_can = 1/√Z_Q = 0,05: cincuenta veces la amplitud heredada.
- **Los modos** arrancan durante la inflación, cuando k = 100·aH (unos 10 e-folds antes del final para el modo más largo). Después atraviesan el final y el recalentamiento con la ecuación de `c32b`.

## Las filas

| Fila | Meseta | Estado | k_max | N_Q | a_switch | L_c/r_H |
|---|---|---|---|---:|---:|---:|
| R0 | suma | ε = 10⁻³ al final | 4 | 2,3727 | 10,727 | 3,18 |
| R0p | polo | ε = 10⁻³ al final | 4 | 2,4106 | 11,141 | 3,20 |
| **V1** | **polo** | **vacío desde la inflación** | **4** | **2,1095** | **8,244** | **3,07** |
| V1s | suma | vacío desde la inflación | 4 | 2,0722 | 7,942 | 3,01 |
| V2 | polo | vacío, K_ini = 300 | 4 | 2,1097 | 8,245 | 3,07 |
| V3a | polo | vacío | 2 | 2,1098 | 8,247 | 3,07 |
| V3b | polo | vacío | 8 | 2,1083 | 8,234 | 3,07 |
| V3c | polo | vacío | 2·a·√(−MT2) | 2,1098 | 8,247 | 3,07 |
| V6 | polo | ε_can al final, sin historia | 4 | 2,0618 | 7,860 | 3,66 |
| N1 | polo | V1, rtol/10 y el doble de k | 4 | 2,1095 | 8,244 | 3,04 |

**Puertas:**
- **G0:** R0 reproduce `q_bridge` a 10⁻¹⁵, con N = 2,37274 y a = 10,7268.
- **G1:** el modo sin masa en de Sitter se congela en H²/(4π²Z_Q) con un error del 0,42 %.
- **G2:** |N1 − V1| = 5×10⁻⁸.
- **G3:** todas las filas llegan al umbral.

## Lo que se lee

- **Coincide con A4b.** El explorador dio 2,41 con la amplitud prescrita y 2,11 con el vacío. Eso es exactamente R0p (2,4106) y V1 (2,1095), con el fondo de polo: la diferencia con A4b es de 0,0008 e-folds.
  - Las dos implementaciones son independientes: no he leído el código de A4b.
  - El 2,41 de A4b no estaba mal comparado con el 2,37 de la cadena. Venía de la meseta de polo, mientras que `q_bridge` se ejecutó con la suma.
- **La parte ultravioleta del vacío.** Con ε_can, el vacío de los modos que no son taquiónicos ya aporta 0,0045 a la varianza al final de la inflación, casi la mitad del umbral. Con k_max = 8 aporta 0,018, por encima del umbral.
  - Aun así, N_Q no cambia (V3a–V3c), porque esa parte decae como 1/a² y la banda taquiónica crece de forma exponencial.
  - Con k_max = 8, la varianza baja primero por debajo del umbral y luego lo cruza al alza: es el cruce que cuenta la definición de `c32b`.
- **La historia inflacionaria pesa poco.** Arrancar el vacío al final de la inflación, sin historia (V6), adelanta N_Q 0,05 e-folds y ensancha L_c. Los modos son pesados durante la inflación (m²/H² = 2,91), así que el vacío adiabático es casi el de Bunch–Davies.
- **La meseta.** Pasar de la suma al polo retrasa N_Q en 0,04 e-folds con cualquiera de los dos estados.
- **El retículo (fila L, informativa).** Con el espectro de V1, dos retículos de 24³ (semillas 3203 y 3204) llegan al 90 % de celdas ordenadas en t = 61,8 (N = 2,26). Eso es 13 unidades de código después del cambio, como en `q_bridge`. La densidad suavizada en su ventana es λ_s = 6,49 y 6,36, frente a 6,06 y 5,41 en `q_bridge`.

## Qué cambia en la cadena

- **`chain/receta_universo.py`** toma N_Q de U74 (V1) y guarda el de `q_bridge` como referencia.
  - Las e-folds de la red en la era del inflatón pasan de 14,01 a **14,28**.
  - ℓ_Q baja 0,39 en las tres filas de F.
  - Nada más cambia en `results/receta_universo.json`.
- **El contrato, en el eslabón 6** (χ → curvatura → ordenación de Q), añade la evidencia de U74. Lo abierto pasa de «normalización heredada» a «normalización cinética de Q tomada de la F de la cadena, no derivada de la acción común».
  - El estado del eslabón (PASS_CONNECTION) no cambia, ni ningún otro veredicto.
- **Los artículos no cambian.** `paper_numbers_v3/v4` siguen leyendo `q_bridge.json`. Su frase «about 14 e-folds in the inflaton era» vale con los dos números, así que no hace falta tocar el preprint.

## Lo que U74 no cubre

- Q sigue siendo espectador: sin backreaction.
- La normalización cinética de Q no se **deriva**: U74 hace explícita la que la cadena ya usa. Si `thermal.py` tuviera otro origen para su factor, ε_can cambiaría en O(1). A razón de ΔN ≈ 0,077 por unidad de ln ε, un factor 10 movería N_Q unas 0,18 e-folds.
- La densidad de la red al nacer y su memoria (U67c, A4k), y lo no lineal (U72, U73).
