# Validación del port nativo

## Actualización: v0.2.0-experimental (30 de noviembre de 2026)

[Release](https://github.com/sergiozxp/mininec-native-windows/releases/tag/v0.2.0-experimental) y [CI Windows/Linux](https://github.com/sergiozxp/mininec-native-windows/actions/runs/46347357850) exitosas. La regresión de exportación comprueba 100 frecuencias y 70 300 filas de patrón, cuadrículas parciales, ROE y bloques PATTERN DATA.

Según el informe de Codex sobre una ejecución real en el servidor Ubuntu de NEC2CG con Wine 9.0~repack-4build3, el EXE de la prerelease completó el ejemplo oficial (100 frecuencias), código de salida 0, 2,78 s de tiempo real y 2,32 s informados por el motor. Generó parameters.csv, timings.csv, pattern.csv, native_output.txt y summary.txt; stdout y stderr de la simulación vacíos. La advertencia de wine32 ausente no impidió ejecutar el EXE x64. No se alteraron los servicios ni la página pública. No se adjuntaron los resultados brutos del servidor a este informe.

El EXE publicado mide 1 235 968 bytes; SHA-256: 0ae9acc6c931feb3fb29f6ac445355606aaf30c6496bf3acb48842c049b35f25. Importaciones directas verificadas en CI: KERNEL32.dll y msvcrt.dll. No necesita Python, NumPy ni SciPy.

Esto confirma compatibilidad operativa en el caso ensayado, no equivalencia electromagnética general. Pendiente: comparación diferencial de los patrones exportados con PyMININEC, otros modelos y verificación de integración JSON con NEC2CG.

## Evidencia histórica del 29 de noviembre de 2026

Los apartados siguientes corresponden al prototipo previo a v0.2.0.

Fecha de pruebas: 29 de noviembre de 2026. Referencia: PyMININEC MIT, commit `3b0b3b836f0c785c30a6d78bf30028b8eff88c5b`.

## Resultados

Las pruebas diferenciales documentadas para las etapas 2a–2d cubrieron cuadratura, cargas, conductividad finita de hilo, dipolo/V invertida/delta/Yagi en espacio libre, imágenes de suelo ideal y real, y campos/patrones. Ver [`FASE1.md`](FASE1.md) para precisión de funciones especiales y matriz, y el informe de etapas de la carpeta de evidencias de desarrollo.

El EXE Windows se ejecutó con el ejemplo `examples/dipolo_40m_mininec_ok.txt`: barrido 100 puntos, 6,5–8,1 MHz. Las 100 impedancias pasaron la comparación ajustada a la precisión decimal impresa por PyMININEC. Error máximo con la referencia PyMININEC a precisión completa: `1,0224e-10 ohm`. Tiempo nativo observado: aproximadamente `0,20 s`. El CSV comparativo está en `validation/`.

La comparación inicial falló en 100 puntos, con error máximo de 108,07 ohm. Se corrigió la relación de conectividad entre pulsos: dos conductores que comparten un tramo vecino deben considerarse relacionados, igual que en `Geo.is_connected()` de PyMININEC. Tras el cambio, se repitieron las regresiones 2a–2d y pasaron.

## Alcance de las pruebas y límites

- El ensayo de CLI publicado verifica impedancia de entrada para una geometría y un barrido específicos. No es prueba de compatibilidad de todo el formato TXT.
- La CLI no implementa todavía el contrato completo de `src/mininec_cli.py` del repositorio `mininec-windows`; acepta solo un subconjunto explícito descrito en README.
- No hay workflow CI Windows ni ejecución automatizada en GitHub Actions. El EXE PE fue ejecutado directamente en Windows en la prueba descrita.
- No se ha hecho validación cruzada con NEC-2; la equivalencia aquí es contra PyMININEC, no una demostración de exactitud física universal.
- Faltan validaciones de vertical con radiales/suelo, intersecciones arbitrarias, geometrías aleatorias, errores singulares y totalidad de salidas de patrón.
- Para suelo real, la formulación de referencia usa reflexión de Fresnel en campo lejano mientras la matriz usa el método de imágenes ideal. Por tanto, no se interpreta la integral de radiación como eficiencia/pérdida de suelo.

## Datos del binario

- Plataforma: PE Windows x64.
- Tamaño: `2 651 835 bytes`.
- SHA-256: consultar `SHA256SUMS.txt` para el archivo incluido en la raíz y el ZIP portable.
- Importaciones DLL observadas: `KERNEL32.dll`, `msvcrt.dll`.
- No se usaron `-ffast-math` ni `-Ofast`.

Esta es una versión experimental. Los resultados y el código deben revisarse para cada geometría antes de usarlos en trabajo científico.
