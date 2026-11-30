# MININEC nativo para Windows x64 (experimental)

Port experimental en C++17 derivado de PyMININEC, con el mismo núcleo electromagnético en las rutas cubiertas. Incluye un ejecutable Windows x64 y su código fuente. La publicación está destinada a evaluación y pruebas reproducibles; todavía no es un reemplazo completo de PyMININEC ni del proyecto `mininec-windows`.

## Descarga y ejecución

Descarga [`bin/mininec-native.exe`](bin/mininec-native.exe) y un archivo de entrada compatible. Desde PowerShell:

```powershell
.\mininec-native.exe --input .\examples\dipolo_40m_mininec_ok.txt --output .\salida --timings
```

Se generan `parameters.csv`, `timings.csv`, `native_output.txt` y `summary.txt`. El código de salida distinto de cero indica error. La impedancia exportada es R y X en ohmios; el barrido del ejemplo contiene 100 puntos entre 6,5 y 8,1 MHz.

## Sintaxis TXT admitida actualmente

El lector acepta `FREQ`, varios `WIRE`, `EXCITATION`, `GROUND`, `SWEEP`, y la cuadrícula angular canónica `THETA 0 5 37` / `PHI 0 5 72`. Para el estado actual:

- `WIRE`: `tag segmentos x1 y1 z1 x2 y2 z2 radio`, unidades métricas.
- `EXCITATION`: índice de pulso según la convención interna de esta CLI, empezando en 1; no es una tarjeta NEC-2 estándar.
- `GROUND`: `0 0 0` para espacio libre; o `epsilon sigma 0` para la formulación de suelo actualmente implementada.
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
