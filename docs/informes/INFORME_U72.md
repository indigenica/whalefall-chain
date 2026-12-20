# INFORME U72 · Q se ordena y deja contornos de cuerda persistentes

2026-12-07 22:28:43 +01:00 (Madrid). Piloto de WHALEFALL con la acción tensorial de U67, la semilla lineal físicamente motivada de U67c y el criterio de holonomía del puente MAPPA. [Preregistro y enmienda del control](../preregistros/ESPEC_U72.md) · [Puente MAPPA](../cadena/PUENTE_MAPPA.md)

## Resultado principal

**PERSISTENCIA RESUELTA EN CONTORNOS.** El tensor $Q$ comienza con RMS de solo 0,0147 respecto al punto simétrico. Las tres evoluciones emparejadas alcanzan el umbral de orden extendido en $\tau=6,25$, a $\ell=3,47$. Hay 216 contornos de lado comóvil 4 que dan holonomía $\mathbb Z_2$ negativa en las tres corridas durante $\tau=6,25,\ 6,50,\ 6,75$. En la ventana siguiente, $\tau=6,50,\ 6,75,\ 7,00$, hay **434 contornos comunes**. En esas ventanas también hay lazos negativos de lado 8 en todas las corridas. La segunda semilla da 422 contornos persistentes en esta última ventana en la malla $64^3$. Cada cifra cuenta caras de una red de observación. Varios contornos pueden rodear distintos tramos de la misma cuerda.

| Corrida | Malla | Paso | Negativos certificados al inicio | A $\tau=6,25$ | A $\tau=7$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | $64^3$ | 0,025 | 0 | 216 | 750 |
| B | $96^3$ | 0,025 | 0 | 340 | 1 015 |
| C | $64^3$ | 0,0125 | 0 | 220 | 750 |
| D · segunda semilla | $64^3$ | 0,025 | 0 | 185 | 684 |
| L · continuación lineal | $64^3$ | — | 0 | 1 | 131 |

Al inicio, A, B y C marcan 1 908 caras brutas y las 12 288 son indeterminadas a la brecha física fijada. En $\tau=6,25$, las tres ramas no lineales emparejadas tienen aproximadamente el 56 % de los vértices de observación con brecha $\ge0,5$. La continuación lineal tiene cero vértices por encima de esa cota en ese instante. Al dividir el paso por dos, cambia poco el número de lazos. Aumentar la resolución espacial sí aumenta el número certificado. El resultado que sobrevive a ambos cambios es la intersección de contornos, que se guarda con sus índices. [Lectura de las corridas](../../results/u72/lectura.json)

## Control y resolución

Se usaron un vacío perturbado y un par periódico de cuerdas analíticas. El primer emplazamiento del par resolvía una de las dos cuerdas en $64^3$ con la red de observación $16^3$. Se corrigió el emplazamiento del control sintético para que las dos cuerdas atravesaran caras lejos de sus aristas y para que las posiciones físicas fueran iguales en las dos mallas. En los controles corregidos se recuperan 32 caras para $16^3$ de observación, 16 para $8^3$ de observación y cero para el vacío. Se archivó también el fallo del emplazamiento anterior. La medición de U72, sus criterios y las trayectorias de la semilla quedaron iguales. [Controles](../../results/u72/controles.json)

El pico estimado de la semilla durante el ordenamiento es $k\simeq0,25$ y el modo mínimo de la caja es $0,098$. Para las ventanas medidas, $k_{\rm pico}/(aH)\simeq0,78$–$0,83$. La caja contiene el pico. La malla $96^3$ tiene $a m_r\Delta x\simeq6,9$ cuando aparece el orden extendido y 8,6 en la última salida, frente a la cota 0,5 fijada para contar longitud. Esta prueba resuelve la holonomía de contornos amplios en el interpolante y demuestra su persistencia en instantáneas muestreadas. La longitud y la emisión de una red con núcleos resueltos quedan abiertas. Con la misma caja y una malla uniforme, la cota requeriría del orden de 1 300 nodos por lado en el comienzo de la ventana y 1 650 al final. Esto cuantifica por qué una campaña de emisión necesita concentrar la resolución cerca de los núcleos.

## Cuánto del patrón ya estaba en la semilla

En un análisis posterior, dividimos el campo lineal por su brecha media para comparar geometría a amplitud común. Un factor común positivo deja iguales las rectas propias. A malla $96^3$ y 16 subdivisiones por arista fina, 355 de las 434 caras persistentes también son negativas en esa versión amplificada del estado inicial. La transferencia lineal, amplificada del mismo modo a $\tau=6,50$, coincide con 426 de las 434. Una semilla distinta en el estado inicial coincide con 39 de las 434. Con malla $64^3$ y el mismo refinamiento del contorno se obtienen 340, 424 y 35, respectivamente. Para la segunda semilla se recuperan 333 de sus 422 caras persistentes al mirar su geometría inicial normalizada.

La coincidencia indica que las fases de la semilla predicen buena parte de la ubicación de las señales. El crecimiento no lineal permite que alcancen antes una brecha física que se puede certificar. El control de amplitud equivale a una comparación geométrica y deja abierta la identidad de cada tramo entre instantáneas. A cuatro subdivisiones el certificado es más conservador, y el número de coincidencias es menor. [Comparación geométrica](../../results/u72/ancestria.json)

## Qué añade a la cadena

El eslabón 6→7 gana una prueba dinámica. Al evolucionar desde un estado simétrico débilmente perturbado con el espectro lineal de Q, la acción completa produce zonas ordenadas en torno a contornos que enlazan degeneraciones de su dirección principal. Se puede partir de las fluctuaciones lineales y medir cuándo aparece la señal resuelta. La prueba cubre la fase de materia anterior al recalentamiento y un valor de $F$. Densidad, olvido del estado inicial hasta el colapso, emisión y abundancia oscura todavía requieren sus propios contrastes.

El siguiente contraste que cambiaría la cadena consiste en usar estas coordenadas de lazos para localizar núcleos con resolución adaptativa, verificar longitud física en dos refinamientos y medir $\xi$ y el espectro a la misma época que una red preparada. U67c ya da un punto de comparación posterior para la pérdida de memoria de la densidad. [Informe U67c](INFORME_U67c.md)

## Reproducción

CPU en Windows con Python, NumPy, SciPy y PyTorch. Desde el directorio principal de la cadena:

~~~text
python -B audit/puente_mappa/u72.py controles
python -B audit/puente_mappa/u72.py A
python -B audit/puente_mappa/u72.py B --hilos 8
python -B audit/puente_mappa/u72.py C
python -B audit/puente_mappa/u72.py D
python -B audit/puente_mappa/u72.py L
python -B audit/puente_mappa/leer_u72.py
python -B audit/puente_mappa/ancestria.py
~~~
