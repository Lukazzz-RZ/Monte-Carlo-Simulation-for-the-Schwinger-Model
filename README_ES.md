# Simulación Monte Carlo del modelo de Schwinger

[English](README.md) · [Memoria / arXiv](https://arxiv.org/abs/2611.05402) · [Código fuente](src/) · [Compilación y prueba](.github/workflows/windows-build.yml)

**Implementación en C de algoritmos Monte Carlo para el modelo de Schwinger en (1+1) dimensiones, en su formulación dual de monómeros, dímeros y lazos.** El proyecto se desarrolló como parte de un Trabajo de Fin de Grado en Física de la Universidad de Zaragoza (2025–2026) y estudia observables gauge y fermiónicos en función de la masa, el acoplamiento y el ángulo topológico.

## Resultado representativo

![Mapa de calor de la respuesta topológica frente al ángulo y la masa](docs/figures/topological_response_heatmap.svg)

*Estimador de la respuesta topológica ⟨q⟩ frente a θ/π y m/g, para β = 14,4 y una red de 12 × 12. Cada celda representa un ángulo muestreado para una de las cuatro masas discretas; **no se interpola entre masas**. La figura procede de [datos redondeados del TFG](docs/data/topological_response_preview.csv). Se omiten las barras de incertidumbre en esta vista general; la memoria contiene el análisis estadístico y la interpretación física. No corresponde al barrido predeterminado del código publicado actualmente.*

## Características principales

- **Formulación dual:** números de ocupación de plaqueta, lazos fermiónicos, dímeros y monómeros.
- **Actualizaciones Monte Carlo:** movimientos locales de plaqueta y algoritmos de gusano abierto y cerrado.
- **Observables:** plaqueta, densidades de dímeros y monómeros, estimador de respuesta topológica y condensado quiral.
- **Reponderación del signo:** almacenamiento del signo y de los observables multiplicados por él para el posterior análisis.
- **Comprobaciones automáticas:** compilación mediante CMake y comprobaciones de repetibilidad en GitHub Actions.

## Compilación y ejecución

Compilación con CMake ≥ 3.20 y un compilador C11 (GCC/Clang en Linux o MSVC en Windows).

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
python -m pip install -r analysis/requirements.txt
python scripts/smoke-test.py build/SchwingerWorm
```

En Windows usa `build/Release/SchwingerWorm.exe` para la prueba. Para una demostración corta, ejecuta el programa con `--quick --seed 12345` en un directorio nuevo. Sin opciones se conserva el barrido original. Utiliza directorios separados para evitar sobrescribir resultados.

**Importante:** sin opciones el ejecutable comienza el barrido de parámetros configurado en `src/Main.c`; **no** muestra un menú interactivo. Los parámetros originales requieren un tiempo de cálculo considerable.

### Parámetros predeterminados

| Parámetro | Valor |
| --- | --- |
| Tamaño del retículo | `Nx = Nt = 10` |
| Acoplamiento gauge | `β = 10` |
| Masa | `m/g = 1` |
| Ángulos topológicos | `θ/π = 0; 0,25; …; 2` |
| Termalización | 100 000 pasos Monte Carlo por punto |
| Medidas | 50 176 por punto |
| Separación entre medidas | 10 pasos |

Los parámetros y barridos se definen en [`src/Main.c`](src/Main.c) y las dimensiones de la red en [`include/Lattice.h`](include/Lattice.h). Para un experimento más corto, modifica las constantes y recompila. Un paso Monte Carlo comprende un barrido de plaquetas, `max(1, V/10)` intentos de gusano y un segundo barrido.

## Resultados generados

Al ejecutarlo desde la raíz se crea `Results/` con los siguientes archivos:

| Archivo | Contenido |
| --- | --- |
| `Series_*.dat` | Parámetros, paso Monte Carlo, diez observables, signo de configuración y diez observables multiplicados por el signo |
| `Thermalization_*.txt` | Evolución de la plaqueta media y la densidad de dímeros durante la termalización |

Son **medidas brutas**, no estimaciones estadísticas finales. En particular, los valores `q` y `q²` no constituyen por sí solos la susceptibilidad topológica definida por la curvatura de la energía libre: debe tenerse en cuenta su término de derivada explícita.

## Análisis estadístico

Instala las dependencias de `analysis/requirements.txt` y consulta la [guía de análisis](analysis/README.md) para reponderación del signo, jackknife por bloques, diagnósticos de autocorrelación y figuras históricas.

## Validación y reproducibilidad

El [flujo automático](.github/workflows/windows-build.yml) compila en Linux y Windows y ejecuta [una prueba de repetibilidad](scripts/smoke-test.py): verifica 256 medidas finitas, el número de columnas y la coincidencia entre dos ejecuciones con semilla fija del mismo ejecutable.

CTest comprueba valores conocidos de Bessel, estados de dímeros y monómeros, derivadas de los pesos de plaqueta y simetría de reflexión. La prueba corta ejecuta también el análisis estadístico sobre archivos generados. No verifica el equilibrio ni el balance detallado.

La versión portable sustituye las fuentes aleatorias originales por PCG32 y registra la semilla. Cambia la secuencia aleatoria, por lo que no reproduce bit a bit los resultados históricos; tampoco garantiza identidad entre plataformas. Es una prueba técnica, no una demostración de ergodicidad ni de corrección física.

## Estructura

```text
include/       Cabeceras y parámetros del retículo
src/           Código C: actualizaciones, medidas, inicialización y salida
docs/data/     Datos redondeados de la figura del README
docs/figures/  Figuras ilustrativas
scripts/       Prueba corta aislada
CMakeLists.txt Compilación C11 portable
```

## Contexto académico

Este repositorio acompaña **_Worm Algorithms for the Schwinger Model_**, Trabajo de Fin de Grado en Física, Universidad de Zaragoza (2025–2026). La formulación dual procede de trabajos previos de teoría de campos en el retículo; aquí se comparte su implementación y estudio numérico.

**Referencia:** Lucas Ramírez Zalduendo, *Worm Algorithms for the Schwinger Model*, Trabajo de Fin de Grado, Universidad de Zaragoza (2026), dirigido por Alejandro Vaquero Avilés-Casco. [arXiv:2611.05402 (hep-lat)](https://arxiv.org/abs/2611.05402) · [DOI](https://doi.org/10.48550/arXiv.2611.05402).

Si utilizas este trabajo, cita la memoria e identifica el commit de software utilizado. Los metadatos de citación están en [CITATION.cff](CITATION.cff).

## Validación científica y versión histórica

La implementación anterior se conserva en [archive/pre-portability](https://github.com/Lukazzz-RZ/Monte-Carlo-Simulation-for-the-Schwinger-Model/tree/archive/pre-portability). La versión actual supera las pruebas analíticas locales y técnicas, pero aún no se ha completado una comparación estadística en equilibrio frente a referencias independientes y la versión archivada. Los parámetros físicos y la duración de producción se configuran en el código; macOS no se ha verificado.

