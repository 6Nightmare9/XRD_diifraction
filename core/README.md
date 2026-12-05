# Ядро xrdcore — вычислительное ядро XRD

Ядро xrdtoolkit: чтение профилей (`.mdi` и текстовые), фон, поиск пиков,
метрики качества, полнопрофильное уточнение (Le Bail / Pawley) и оценка
кандидатов по пробной подгонке.

Внешние зависимости отсутствуют: используется только стандартная библиотека
C++17 (никаких Eigen, Boost, nlohmann).

Подробное описание — [../docs/CORE_ENGINE_RU.md](../docs/CORE_ENGINE_RU.md),
контракты данных — [../docs/CONTRACTS_RU.md](../docs/CONTRACTS_RU.md).

## Состав

| Путь | Назначение |
|------|------------|
| `include/xrd/profile.hpp`, `src/profile.cpp` | Чтение `.mdi` (по спецификации `legacy_mdi/mdi_format.md`) и текстовых профилей, восстановление оси 2θ, формулы Брэгга |
| `include/xrd/spectrum.hpp` | Компоненты спектра излучения (одночастотный режим и дублет) |
| `include/xrd/background.hpp`, `src/background.cpp` | Фон полиномом Лежандра с итеративным исключением пиков, SNIP, ручной фон со сплайном |
| `include/xrd/peaks.hpp`, `src/peaks.cpp` | Сглаживание Савицкого–Голэя, оценка шума, поиск пиков, FWHM по локальному базису |
| `include/xrd/metrics.hpp`, `src/metrics.cpp` | Rp, Rwp, SSE, RMSE; χ², χ²red, Rexp, GOF — `null` с причиной, если нет σ |
| `include/xrd/engine.hpp`, `src/engine.cpp` | Уточнение Le Bail/Pawley, псевдо-Войг и Томпсона–Кокса–Хастингса, Уильямсон–Холл, ранжирование кандидатов |
| `include/xrd/linalg.hpp`, `src/linalg.cpp` | Решение систем, МНК, базис Лежандра, LDLᵀ |
| `include/xrd/json.hpp`, `src/json.cpp` | Разбор и сериализация JSON |
| `include/xrd/csv.hpp`, `src/csv.cpp` | Чтение и запись CSV |
| `include/xrd/version.hpp` | Версия ядра |
| `src/cli.cpp`, `src/main.cpp` | Команды командной строки |
| `tests/` | Тест-раннер и тесты |
| `tools/bench_core.cpp` | Замер этапов и пропускной способности |
| `tools/run_tests.sh` | Сборка и запуск тестов |

## Сборка и запуск тестов

```bash
cd core
./tools/run_tests.sh
```

Скрипт выполняет:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/xrdcore_tests
```

и печатает сводку вида `67 тестов, 0 провалов`. При провалах скрипт
возвращает ненулевой код.

Ручная сборка:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/xrdcore_tests          # тесты
./build/xrd-core help          # список команд
```

Сборка по умолчанию оптимизированная (`-O2`), предупреждения компилятора
(`-Wall -Wextra -Wpedantic`) включены для всех целей и должны быть пустыми.

Готовые исполняемые файлы для Linux и Windows (вторая — кросс-сборка через
mingw-w64) собираются скриптом `tools/build_core_binaries.sh` из корня
репозитория.

Опция `XRD_WITH_ENGINE` (вкл. по умолчанию) подключает движок уточнения:
без неё команды `refine` и `rank` не собираются.

## Требования

- CMake 3.16 или новее (`apt-get install -y cmake ninja-build`)
- компилятор с поддержкой C++17 (g++ 12.2 и выше)
- для Windows-сборки: `apt-get install -y g++-mingw-w64-x86-64`

## Команды

```
xrd-core profile    --input ФАЙЛ              профиль → JSON
xrd-core background --input ФАЙЛ              фон профиля
xrd-core peaks      --input ФАЙЛ              пики над фоном
xrd-core metrics    --observed ФАЙЛ --calculated ФАЙЛ   Rp, Rwp, χ², GOF
xrd-core refine     --input ФАЙЛ --phases ФАЙЛ  полнопрофильное уточнение
xrd-core rank       --input ФАЙЛ --candidates ФАЙЛ   оценка кандидатов
```

Каждая команда печатает JSON схемы `xrdtoolkit/2` в stdout или пишет его
в файл `--out`; при `--csv` дополнительно пишется CSV.

## API

```cpp
// профиль
ProfileRead readProfileFile(const std::string& path);
ProfileRead readMdiFile(const std::string& path);
ProfileRead readTextProfile(const std::string& path);

// фон
std::vector<double> backgroundPolynomial(const std::vector<double>& x,
                                          const std::vector<double>& y,
                                          const std::vector<double>& weights,
                                          int degree, int iterations,
                                          double exclude_sigma);

// пики и метрики
std::vector<Peak> detectPeaks(...);
QualityMetrics computeMetrics(...);

// уточнение и кандидаты
RefineResult refinePattern(const std::vector<double>& x,
                            const std::vector<double>& y,
                            const std::vector<ReferencePhase>& phases,
                            const std::vector<SpectrumComponent>& spectrum,
                            const RefineConfig& cfg,
                            const std::vector<double>* sigma = nullptr,
                            const std::vector<double>* background = nullptr,
                            const std::vector<double>* background_offset = nullptr,
                            const std::vector<double>* weights_source = nullptr,
                            double noise_gain = 1.0);
std::vector<CandidateEvaluation> rankCandidates(...);
```

Подробности API (JSON, CSV, тест-раннер) — в предыдущих разделах этого
файла и в `docs/CORE_ENGINE_RU.md`.

## Тест-раннер

```cpp
TEST(name)                 // объявляет и регистрирует тест
CHECK(cond)                // проверка условия
CHECK_EQ(a, b)             // проверка равенства
CHECK_STR_EQ(a, b)         // проверка равенства строк
CHECK_NEAR(a, b, eps)      // проверка равенства чисел с допуском
```

Провал печатает имя теста, файл и строку. В конце выводится сводка
`N тестов, M провалов`; при провалах код возврата — 1.
