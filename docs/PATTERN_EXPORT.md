# Exportación de patrones (experimental)

La CLI admite cuadrículas THETA/PHI configurables, con dominio superior (0–90 grados de cenit) cuando se especifica GROUND. Omitir GROUND significa espacio libre; GROUND 0 0 0 selecciona suelo perfecto. PHI admite el extremo 360 cuando se solicita explícitamente. Se limita el total a cinco millones de filas.

pattern.csv conserva frecuencia, theta, phi, campos complejos y ganancias por punto. native_output.txt incluye un bloque PATTERN DATA con cinco columnas numéricas por frecuencia. parameters.csv incluye impedancia, referencia, reflexión, S11 en dB, ROE, desadaptación y máximo de ganancia muestreado con dirección. Valores indefinidos de ROE/desadaptación y S11 en adaptación perfecta quedan vacíos. No se informa directividad inferida de una cuadrícula parcial ni eficiencia física de suelo real.

No se han cambiado las ecuaciones del campo. Las pruebas de regresión de exportación verifican dimensiones, coincidencia entre subcuadrículas, parámetros derivados, barrido de 100 frecuencias y rechazo de entradas inválidas. Todavía se requiere comparación diferencial de patrones con PyMININEC para dipolo, V, delta y Yagi, y prueba del EXE bajo Wine antes de producción. La rama no sustituye el binario histórico en main.
