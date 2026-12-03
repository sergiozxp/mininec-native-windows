# MININEC nativo para Windows x64 (experimental)

Port experimental en C++17 derivado de PyMININEC, con el mismo núcleo electromagnético en las rutas cubiertas. Incluye un ejecutable Windows x64 y su código fuente. La publicación está destinada a evaluación y pruebas reproducibles; todavía no es un reemplazo completo de PyMININEC ni del proyecto `mininec-windows`.

## Versión v0.5.0-experimental

[Descargar `mininec-native.exe` para Windows x64](https://github.com/sergiozxp/mininec-native-windows/releases/download/v0.5.0-experimental/mininec-native.exe) · [Todas las Releases](https://github.com/sergiozxp/mininec-native-windows/releases).

Esta versión admite la unión de tres o más conductores cuyos extremos coinciden en un mismo punto. El modelo crea una conexión de pulso entre cada rama añadida y el primer conductor del punto, siguiendo el orden de conectividad de PyMININEC; las corrientes de las ramas se conservan en la continuidad del nodo. La sintaxis TXT, la numeración de pulsos para los modelos previos y los formatos de salida no cambian. Sigue siendo una versión experimental.

## Versión publicada v0.2.0-experimental (30 de noviembre de 2026)

**[Descargar la versión actual desde Releases](https://github.com/sergiozxp/mininec-native-windows/releases)** · [EXE directo](https://github.com/sergiozxp/mininec-native-windows/releases/download/v0.2.0-experimental/mininec-native.exe)

El nuevo ejecutable Windows x64 autónomo (1 235 968 bytes) no requiere Python, NumPy ni SciPy. Sus importaciones directas son KERNEL32.dll y msvcrt.dll. El código fuente correspondiente está fijado en [v0.2.0-experimental](https://github.com/sergiozxp/mininec-native-windows/tree/v0.2.0-experimental); los archivos históricos de main y bin/ no corresponden necesariamente a esta versión.

Novedades: cuadrículas THETA/PHI configurables; patrones de radiación para todas las frecuencias en pattern.csv y bloques PATTERN DATA en native_output.txt; parameters.csv con R, X, impedancia de referencia, S11, ROE, pérdidas por desadaptación y ganancia máxima muestreada con dirección. Con suelo, THETA se limita a 0–90 grados de cenit; sin GROUND se usa espacio libre, y GROUND 0 0 0 indica suelo perfecto. El ejemplo oficial usa THETA 0 5 19 y PHI 0 10 37. Véase la [documentación de exportación de esta versión](https://github.com/sergiozxp/mininec-native-windows/blob/v0.2.0-experimental/docs/PATTERN_EXPORT.md).

### Compatibilidad con Linux mediante Wine 9.0

El 30 de noviembre de 2026, según el informe de ejecución de Codex en el servidor Ubuntu de NEC2CG, el EXE de la prerelease completó el ejemplo oficial bajo Wine 9.0~repack-4build3:

| Indicador | Resultado |
|---|---|
| Frecuencias | 100 |
| Tiempo real | 2,78 s |
| Tiempo informado por el motor | 2,32 s |
| Código de salida | 0 |
| Archivos generados | parameters.csv, timings.csv, pattern.csv, native_output.txt, summary.txt |
| stdout y stderr de la simulación | Vacíos |

Wine advirtió sobre la ausencia de wine32, sin impedir la ejecución x64. No se modificaron la página pública ni los servicios del servidor. El resultado acredita compatibilidad operativa para este caso, no precisión electromagnética general ni integración JSON completa. No se dispone aquí de los archivos brutos de esa ejecución.

Las [pruebas automatizadas de Windows y Linux](https://github.com/sergiozxp/mininec-native-windows/actions/runs/46347357850) también pasaron, incluyendo 70 300 puntos de patrón para el barrido de ejemplo. La comparación diferencial de patrones de la nueva CLI frente a PyMININEC sigue pendiente. La versión conserva su carácter experimental.

Para reproducir la prueba en Linux (en un directorio de trabajo aislado, usando el EXE de la Release):

```sh
wine mininec-native.exe --input examples/dipolo_40m_mininec_ok.txt --output salida --timings
```

SHA-256 del EXE publicado: `0ae9acc6c931feb3fb29f6ac445355606aaf30c6496bf3acb48842c049b35f25`.

## Información histórica del prototipo anterior

Las secciones siguientes describen la versión inicial de main y su binario histórico, no la prerelease v0.2.0. Las restricciones de exportación y ausencia de CI indicadas allí corresponden a ese estado anterior.

## Descarga y ejecución (prototipo histórico)

Descarga [`bin/mininec-native.exe`](bin/mininec-native.exe) y un archivo de entrada compatible. Desde PowerShell:

```powershell
.\mininec-native.exe --input .\examples\dipolo_40m_mininec_ok.txt --output .\salida --timings
```

Se generan `parameters.csv`, `timings.csv`, `native_output.txt` y `summary.txt`. El código de salida distinto de cero indica error. La impedancia exportada es R y X en ohmios; el barrido del ejemplo contiene 100 puntos entre 6,5 y 8,1 MHz.

## Sintaxis TXT admitida actualmente

El lector acepta `FREQ`, varios `WIRE`, `EXCITATION`, `GROUND`, `SWEEP`, y la cuadrícula angular canónica `THETA 0 5 37` / `PHI 0 5 72`. Para el estado actual:

- `WIRE`: `tag segmentos x1 y1 z1 x2 y2 z2 radio`, unidades métricas.
- `EXCITATION`: índice de pulso según la convención interna de esta CLI, empezando en 1; no es una tarjeta NEC-2 estándar.
- `GROUND`: `0 0 0` para suelo perfecto (omitir GROUND para espacio libre); o `epsilon sigma 0` para la formulación de suelo actualmente implementada.
- `SWEEP`: `paso_MHz número_de_puntos`, después de una única tarjeta `FREQ`.

Las instrucciones desconocidas, duplicadas o fuera del subconjunto se rechazan. No se admiten todos los dialectos ni tarjetas NEC-2/PyMININEC. `--reference-impedance` se reconoce en la CLI, pero en esta versión no se usa para producir S11/ROE; no se deben interpretar esos valores como resultados disponibles.

## Qué se ha validado

- Fases diferenciales 2a–2d: cargas y efecto pelicular, dipolo/V/delta/Yagi en espacio libre, dos casos de suelo, y campos/patrones dentro de la cobertura documentada en [`docs/VALIDACION.md`](docs/VALIDACION.md).
- Prueba de extremo a extremo del EXE PE en Windows con el TXT de ejemplo: 100/100 impedancias compatibles con la salida redondeada de PyMININEC. Error máximo contra PyMININEC a precisión completa: `1,0224e-10 ohm`; tiempo medido del motor en Windows: aproximadamente `0,20 s`.
- El CSV de la comparación redondeada está en [`validation/comparacion-pymininec-2026-11-29.csv`](validation/comparacion-pymininec-2026-11-29.csv).

Las pruebas no constituyen validación completa de todos los modelos, tarjetas, plataformas o situaciones físicas. No hay aún workflow de CI Windows en este repositorio.

## Limitaciones importantes

- CLI y formato de entrada son experimentales y parciales; no se garantiza compatibilidad completa con `mininec-windows`.
- La prueba pública de barrido usa la antena de tres segmentos geométricos del ejemplo, no representa por sí sola todos los hilos conectados.
- No se han verificado una vertical alimentada en la base, radiales, contactos con suelo, intersecciones de hilos, entradas aleatorias, matriz singular ni todos los errores posibles.
- En suelo real, la réplica del esquema de PyMININEC usa imágenes ideales en la matriz y Fresnel en campo lejano. No se debe interpretar la integral relativa reportada como eficiencia física ni atribuirle pérdidas del suelo.
- No hay comparación cruzada publicada con NEC-2; PyMININEC es la referencia diferencial de esta versión.
- El campo lejano depende de la cuadrícula angular canónica; su CLI y exportación no equivalen a todas las opciones disponibles en PyMININEC.
- Tamaño del ejecutable: 2 651 835 bytes. No es una meta de optimización.

## Compilar desde el código

Con MinGW-w64 GCC y Python no requerido:

```sh
x86_64-w64-mingw32-g++ -std=c++17 -Os -flto -ffunction-sections -fdata-sections -static -s -Wl,--gc-sections src/native_cli.cpp -o mininec-native.exe
x86_64-w64-mingw32-strip --strip-all mininec-native.exe
```

Flags utilizados en el binario publicado. No se usó `-ffast-math`, `-Ofast`, UPX ni bibliotecas numéricas externas. La compilación estática observada importa `KERNEL32.dll` y `msvcrt.dll`. La ejecución que produjo las cifras arriba sí se hizo sobre Windows; la compilación descrita no está automatizada en CI de este repositorio.

## Procedencia y licencia

Derivado exclusivamente del código de PyMININEC, revisión `3b0b3b836f0c785c30a6d78bf30028b8eff88c5b`, de Ralf Schlatterbeck. Se conserva la licencia MIT y sus avisos en [`LICENSE-PyMININEC`](LICENSE-PyMININEC) y [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md). No se usó código de MMANA. Consulte los documentos de validación antes de usar resultados en comparaciones científicas.


## Conductividad del conductor (rama de desarrollo)

La tarjeta opcional `CONDUCTIVITY 58000000` especifica conductividad uniforme de todos los hilos en S/m (cobre de referencia). Al omitirla se conserva el conductor ideal PEC. Para aluminio se puede usar `CONDUCTIVITY 35000000`. Se admite una sola tarjeta, con valor positivo y finito. El solver aplica la impedancia interna por efecto pelicular existente en `multiwire.cpp` a cada frecuencia del barrido; no modifica el modelo de suelo. Los formatos de salida se conservan. La comparación diferencial con PyMININEC y la publicación del binario deben verificarse antes de usar esta extensión en producción.

## Aislamiento y cargas (rama de desarrollo)

- `INSULATION 0.003 3.0`: radio exterior en metros y permitividad relativa, aplicado a todos los hilos. Reproduce el modelo de radio equivalente e inductancia serie de PyMININEC; no incluye tangente de pérdidas dieléctricas.
- `CONDUCTIVITY 58000000`: conductividad del metal en S/m, calculada con su radio físico original.
- `LOAD 16 10 25`: impedancia concentrada R+jX en ohmios en el pulso global 16 (numeración desde 1). Se pueden declarar varias cargas; los valores se mantienen constantes durante el barrido.

Ejemplo: `examples/loop_7MHz_PVC.txt`. Estas opciones son cambios de código fuente, no están necesariamente presentes en el EXE publicado anteriormente.
