# Cierre de Fase 0 y funciones especiales (Fase 1)

**Veredicto: Fase 0 cerrada; pruebas de Fase 1 satisfactorias para la cobertura descrita.** No se inició la Fase 2 ni se publicó nada.

## Alcance y reproducibilidad

- Fuente de referencia: PyMININEC MIT, revisión `3b0b3b836f0c785c30a6d78bf30028b8eff88c5b`; el checkout de referencia quedó limpio al terminar.
- Entorno experimental: Ubuntu 24.04.4; Python 3.12.3, NumPy 1.26.4, SciPy 1.11.4; GCC 13.3.0; MinGW-w64 GCC 13-win32; Wine 9.0 (`/usr/lib/wine/wine64`).
- Flags PE validados: `-std=c++17 -Os -flto -ffunction-sections -fdata-sections -static -s -Wl,--gc-sections`, más `x86_64-w64-mingw32-strip --strip-all`. Linux: `-std=c++17 -O2`. No se usaron `-ffast-math` ni `-Ofast`.
- La tolerancia de referencia fue `1e-9 × max(|referencia|, piso)`. Se concretaron los pisos como **1 Ω** para impedancia y para cada elemento de la matriz (también expresado en Ω); con ello el criterio queda definido incluso para valores próximos a cero. No hubo excepciones por condición numérica ni se relajó el umbral.

## Cierre del trazador: matriz completa y barrido de casos

Se compararon todos los elementos complejos de la matriz, sus índices y la impedancia de entrada. En cada caso se ejecutaron PyMININEC, el trazador nativo Linux y `mininec-trace.exe` bajo Wine.

| Segmentos pares | Frecuencias | Radios | Elementos de matriz por caso | Resultado |
|---:|---|---|---:|---|
| 10 | 3, 14,2, 30 MHz | 1 mm; 42,25 mm | 81 | 6/6 casos pasaron |
| 20 | 3, 14,2, 30 MHz | 1 mm; 42,25 mm | 361 | 6/6 casos pasaron |
| 40 | 3, 14,2, 30 MHz | 1 mm; 42,25 mm | 1.521 | 6/6 casos pasaron |
| 80 | 3, 14,2, 30 MHz | 1 mm; 42,25 mm | 6.241 | 6/6 casos pasaron |

**Total:** 24/24 casos, 82,46 s de tiempo de campaña. El mayor error absoluto de impedancia fue `4,5125×10⁻⁹ Ω` (80 segmentos, 30 MHz, radio 1 mm). El mayor error normalizado respecto de la tolerancia aprobada fue `0,001500` para Z (80, 14,2 MHz, 1 mm) y `1,0405×10⁻⁵` para matriz (20, 30 MHz, 1 mm, elemento `(0,0)`). Ambos máximos son inferiores a 1, que es el límite de aceptación normalizado. No se encontró ningún caso fuera de tolerancia.

El mayor desacuerdo Linux/PE-Windows bajo Wine fue `1,38×10⁻¹⁷ Ω` por elemento de matriz y `2,05×10⁻¹³ Ω` en impedancia. `objdump -p` confirma que `mininec-trace.exe` importa únicamente `KERNEL32.dll` y `msvcrt.dll`, componentes del sistema Windows; no se requieren DLL de terceros. El EXE x64 se ejecutó realmente bajo Wine para los 24 casos. En la inicialización de Wine apareció una advertencia de componente opcional de 32 bits ausente (`syswow64/rundll32.exe`); no afectó la ejecución x64.

Los radios y la malla gruesa se usaron para forzar ramas numéricas distintas y probar equivalencia con PyMININEC. Esta prueba aritmética no certifica que cada combinación radio/segmento sea una discretización físicamente adecuada.

## Funciones especiales

Las pruebas se hicieron contra SciPy/NumPy con un programa de prueba separado, tanto Linux como el PE x64 bajo Wine. `ellipk` recibe el **parámetro** `m=k²` de SciPy; la conversión de interfaz C++ a módulo elíptico se hizo explícita.

| Función | Prueba y dominio medido | Error máximo | Resultado |
|---|---|---:|---|
| Gauss-Legendre propio (Newton) | Órdenes 2, 4, 8 (órdenes usados por PyMININEC) y 16 (cuadratura auxiliar de J); nodos y pesos contra `numpy.polynomial.legendre.leggauss` | Nodo `1,11×10⁻¹⁶`; peso `5,14×10⁻¹⁶` | Pasa; precisión de máquina |
| `ellipk(m)` AGM | 20.017 valores; malla densa en `[0,1)`, aproximaciones logarítmicas a 1, `nextafter(1,0)` y `m=1` | Absoluto `1,33×10⁻¹⁵`; escalado `5,21×10⁻¹⁶`, peor en `m=0,89565` | Pasa, incluido el extremo; `K(1)=+∞` |
| `Jν(z)`, ν=0,1 | 868 valores complejos en el dominio activado por el skin-effect de cobre, radio 1 mm, 3–30 MHz, `|z|=37,07…109,92`; comparación SciPy `jv` | Absoluto `2,655×10¹⁵` por la escala enorme de J en argumento complejo; error escalado `2,31×10⁻¹⁵`. Para `J0/J1`: `1,49×10⁻¹⁵` | Pasa; el error absoluto grande debe leerse junto a `|J|`, no como error relativo |

Una primera prueba de `std::comp_ellint_1(sqrt(m))` detectó `1,75 %` de error escalado justo debajo de `m=1` en el runtime de MinGW. Se reemplazó por la identidad AGM `K(m)=π/[2·AGM(1,√(1−m))]`, se repitieron las pruebas en Linux y Windows y ambas pasaron. Es una corrección explícita de la implementación numérica de la función especial; no modifica las ecuaciones electromagnéticas de PyMININEC.

El criterio de patrón (`≤1e-6 dB`, con piso −60 dB) **no se ejercitó**: el trazador de Fase 0 no calcula patrones. No se reporta como aprobado.

## Inventario NumPy/SciPy de PyMININEC

El inventario AST completo de llamadas con archivo y línea está en [`phase1/NUMPY_SCIPY_INVENTORY.tsv`](phase1/NUMPY_SCIPY_INVENTORY.tsv), regenerable con `phase1/inventory.py`. A continuación se resumen las llamadas del paquete runtime:

| Archivo | Funciones NumPy detectadas |
|---|---|
| `mininec/mininec.py` | `abs`, `angle`, `arange`, `argmin`, `array`, `conj`, `copy`, `cos`, `diag_indices`, `exp`, `eye`, `flip`, `identity`, `isscalar`, `linalg.norm`, `linalg.solve`, `log`, `logical_and`, `logical_not`, `logical_or`, `logical_or.reduce`, `meshgrid`, `ones`, `polynomial.legendre.leggauss`, `prod`, `repeat`, `reshape`, `sign`, `sin`, `sqrt`, `sum`, `tile`, `triu_indices`, `unique`, `where`, `zeros` |
| `pulse.py` | `arange`, `argmax`, `array`, `ix_`, `meshgrid`, `ones`, `zeros` |
| `segment.py` | `linalg.norm`, `log` |
| `taper.py` | `isscalar`, `linalg.norm` |
| `util.py` | `log` |

| SciPy / NumPy clave | Referencia de código | Activación y cobertura del trazador |
|---|---|---|
| `leggauss` | `mininec/mininec.py:40,44` | Se ejecuta al importar el motor para órdenes 2, 4, 8. El trazador tiene nodos/pesos propios y se comparó además orden 16 para su cuadratura Bessel. **Cubierto.** |
| `ellipk` | import `:33`; uso `:3232` | Rama de kernel exacto cuando `exact_kernel` y `radio > srm`; radio grueso activa esa ruta en la prueba. El trazador calcula la corrección y la malla comparó toda la matriz. **Cubierto.** |
| `jv` | import `:33`; uso `:790` | `Skin_Effect_Load.impedance`, órdenes 0/1 solo cuando existe carga de efecto pelicular y `|kr|<110`; cobre finito, frente PEC. La función y cociente se probaron contra SciPy en el dominio activable, pero **el trazador PEC no integra todavía esa carga**. |
| `fixed_quad` | import `:34`; uso `:3299–3300` | Ruta de respaldo si el orden no está en la caché 2/4/8 o el límite inferior `a != 0`; la ruta ordinaria usa la caché. La ruta fallback no está implementada en el trazador. |
| `linalg.solve` | `:2380`; llamada desde `compute()` `:2341–2365` | Resuelve corrientes después de matriz, cargas y RHS. El trazador reproduce la solución para el caso PEC con LU complejo propio y pivoteo. La ruta general de `solve()` con cargas/geometrías del paquete sigue fuera del alcance. |
| Otras NumPy | Archivo TSV, líneas por llamada | Álgebra vectorizada y compleja para geometría, segmentación, conexiones, matriz, campos lejanos/cercanos, cargas y resultados. El prototipo cubre solo el dipolo recto PEC y las operaciones necesarias para su matriz/Z; el resto queda pendiente para fases posteriores. |

En la batería de 24 casos el modelo fue PEC, por lo que no se activó `Skin_Effect_Load`/`jv`; por eso se mantuvieron dos evidencias separadas: equivalencia integral del trazador para matriz/Z PEC y validación de J en su dominio de uso real.

## Tamaño medido y límites

| Binario PE x64 | Tamaño |
|---|---:|
| Baseline Fase 0, mismos flags | 45.568 bytes |
| Trazador Fase 1 (incluye rama elíptica y probes del trazador) | 47.104 bytes |
| Diferencia | +1.536 bytes (+3,37 %) |
| Probe aislado de funciones especiales (solo herramienta de prueba) | 71.680 bytes |

SHA-256 del trazador Fase 1: `d6cd0ec7593221c134a4853d6aa19c20a21f403051ee8cd379cdcb2265e789ca`.

No hay salida de patrón en este trazador, no se probó una V/delta/Yagi ni suelo, cargas o conductividad finita dentro del solver. `fixed_quad` tampoco está cubierto. Esos faltantes impiden usar este resultado como validación funcional completa de PyMININEC o como simulador general.

## Propuesta para Fase 2

1. Portar e integrar la ruta de conductividad finita y cargas, comenzando por `Skin_Effect_Load` y verificando las llamadas Bessel dentro del dominio medido; luego implementar la ruta `fixed_quad` con los órdenes y límites que acepta PyMININEC.
2. Extender geometría/conectividad a más de un hilo; conservar el ensamblaje y el LU propios, comparando matriz completa, RHS, corrientes y Z en referencias PyMININEC separadas.
3. Incorporar suelo, cargas y barridos con una matriz de pruebas por opción, sin umbrales adaptativos implícitos.
4. Añadir campo lejano/patrones solo después de portar sus operaciones NumPy; hacer bloqueante la comparación en dB con piso −60 dB y tolerancia absoluta `1e-6 dB`.
5. Con esas primitivas verificadas, probar V invertida, delta loop y Yagi con geometrías y alimentaciones equivalentes; validar de forma informativa contra NEC-2 sin alterar resultados para forzar coincidencias.

**Detención:** este informe cierra únicamente el alcance solicitado de Fase 1. No comenzar la Fase 2 hasta una autorización separada.
