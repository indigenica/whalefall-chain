# ESPEC U72 · Del orden de Q a contornos de cuerda comprobables

Escrito el 2026-12-07 22:19:39 +01:00 (Madrid), antes de ejecutar el control de red y las corridas nuevas de U72. Usa como antecedentes publicados en el repositorio U67, la estimación lineal de U67c y su prueba de redes ya preparadas. La sonda escalar del puente MAPPA ya se comprobó sobre lazos sintéticos. Los números de U67 archivados se conocen. U72 es un piloto local y evalúa un nacimiento topológico en el interpolante, a escala de contorno.

## Modelo y filas

Acción de U67 para el tensor simétrico completo de diez componentes. Se usa $H_*=a_*=1$ al final de inflación, fondo de materia $a=(\tau/2)^2$ y $\xi_Q R=\tfrac34 H^2$. Sin drenaje. Se comienza en $\tau=4$ con los nueve modos sin traza de la semilla lineal de U67c, misma convención $H_*/(2\pi F)$ y corte $k\le1$, evolucionados linealmente desde el final de inflación (velocidad inicial lineal cero allí). Se incluyen campo y momento transferidos. La integración no lineal empieza antes del umbral de orden. Se conserva el modelo de U67 y se mide antes del recalentamiento. El parámetro $m_r$ es el del quintete de U67. Las unidades de $H_*$ respecto al kernel se fijan igualando $|\mu|/H_*=0,30$ usando la Hessiana del punto simétrico.

Caja periódica $L=64$ en $H_*^{-1}$. Modelo de semilla $F=0,5F_0$. Salidas desde $\tau=4$ hasta 7 en incrementos 0,25. Comparaciones principales de semilla y fase emparejadas.

| Fila | Semilla | $N$ | $\Delta\tau$ | Evolución |
| --- | ---: | ---: | ---: | --- |
| A | 1049 | 64 | 0,025 | Tensor completo |
| B | 1049 | 96 | 0,025 | Tensor completo |
| C | 1049 | 64 | 0,0125 | Tensor completo |
| D | 2081 | 64 | 0,025 | Tensor completo |
| L | 1049 | 64 | — | Continuación lineal con el mismo espectro, informativa hasta saturación |

El control analítico usa un par periódico de cuerdas rectas y un vacío con perturbación que no debe certificar cuerdas. La fila L muestra cuánto permite contar la pura selección de orientación en un campo de amplitud débil. En ninguna fila se impone el director ni se inyecta una línea en la semilla cosmológica.

## Observables y reglas

- Contornos cuadrados sobre la misma red de observación de $16^3$ vértices para todas las mallas. Cada cara tiene lado físico comóvil 4. En una segunda red de observación $8^3$ se usa lado 8. Cada arista recorre todos los nodos finos de esa línea. Retirar traza para calcular cotas. Certificar mediante una cota sobre la brecha de autovalores a lo largo de la interpolación afín por aristas. La brecha mínima primaria es 0,05 en unidades de $Q$. Registrar también 0,02 y 0,10. Ningún descarte se cuenta como signo positivo.
- Registrar en cada salida la fracción de vértices de observación con brecha $\ge0,5$, el promedio de la brecha, el número de lazos negativos brutos, confirmados e indeterminados en ambos tamaños. Registrar qué caras concretas de lado 4 son negativas en tres salidas consecutivas. Esta última es una medida de persistencia en la misma localización.
- Orden local extendido en una salida si al menos la mitad de los vértices de observación tienen brecha $\ge0,5$. La semilla debe iniciar con un RMS $\sqrt{\langle\operatorname{tr}(Q-X_0 I)^2\rangle}<0,10$ y sin orden extendido. El vacío y el par sintético deben responder con signos correctos. La corrida debe permanecer finita y llegar a $\tau=7$.
- Resultado principal del piloto **PERSISTENCIA RESUELTA EN CONTORNOS** si A, B y C muestran orden extendido, y hay al menos cinco caras de lado 4 que permanecen negativas en las tres mismas salidas consecutivas en las tres corridas después de iniciar el orden extendido. Deben aparecer negativos certificados también a lado 8 en esas tres salidas de A, B y C. D comprueba el alcance para otra semilla. Si las condiciones de control o de finalización fallan, la prueba queda **INCONCLUSA**. Si las corridas acaban pero no cumplen el criterio, se informa **SIN PERSISTENCIA COMÚN MEDIDA**.
- Separadamente, solo se permite interpretar una densidad de red con núcleos resueltos cuando $a m_r\Delta x\le0,5$ y se mida convergencia de la longitud. Estimación del alcance infrarrojo con $k_\min=2\pi/L$ y $k_{\rm pico}$ de la transferencia lineal evaluada en la ventana. Si $k_\min\ge k_{\rm pico}$, las señales del piloto carecen de un modo clave. El piloto no está diseñado para medir longitud total, densidad cosmológica, emisión ni la extrapolación al colapso. Tampoco distingue aparición dinámica de una estructura incipiente ya codificada por la fase de la semilla si aquella no se puede certificar en el estado inicial.

## Salidas

Código y datos del piloto en audit/puente_mappa y results/u72. Informe de trabajo en docs/informes. No se modificarán los resultados de U67 ni el contrato al calcular este piloto.


## Enmienda del 2026-12-07 22:25:45 +01:00 (Madrid) · geometría del control

El primer control N64, G16 dio 16 de las 32 caras esperadas. Uno de los núcleos del par auxiliar quedó demasiado cerca de una arista de observación y los desplazamientos iniciales dependían de N. La preparación del control se traslada para colocar ambos núcleos en el interior de las caras, con desplazamientos en coordenadas físicas comunes a ambas mallas. Se conserva el control anterior como ejemplo de geometría ambigua. El detector, los umbrales, el recuento esperado y las filas cosmológicas son los mismos. Al escribir esto ya se han visto las filas A, D y L y el fallo del control.

## Nota del 2026-12-07 22:38:33 +01:00 (Madrid) · numeración

La campaña de contornos de cuerda se registró inicialmente como U71 y pasó a U72 porque Claude ya había usado U71 para otra campaña. La fecha de cabecera corresponde al preregistro original.
