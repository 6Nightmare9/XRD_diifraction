#pragma once

// Импорт файлов в окно: единый список поддерживаемых форматов.
//
// Модуль обслуживает три сценария, и во всех трёх набор расширений берётся
// отсюда, чтобы диалог открытия, перетаскивание мышью и добавление каталога
// не расходились:
//
//   * измерения — .mdi, .xy, .dat, .csv: профили, они попадают в очередь
//     обработки;
//   * эталоны — .cif: структуры, они дополняют библиотеку эталонов.
//
// Импорт проверяет каждый файл по отдельности и возвращает результат по
// каждому файлу: успех, ошибка с причиной или дубликат (файл уже был
// импортирован). Ни один файл не обрабатывается «молча».

#include <functional>
#include <string>
#include <vector>

#include <QString>

#include "core_bridge.hpp"

namespace xrdqt {

/// Тип импортируемого файла.
enum class ImportKind {
    Measurement,  ///< профиль измерения (.mdi, .xy, .dat, .csv)
    Reference,    ///< эталонная структура (.cif)
};

/// Результат импорта одного файла.
struct ImportResult {
    std::string path;            ///< путь как его дал пользователь
    ImportKind kind = ImportKind::Measurement;
    bool ok = false;             ///< файл принят (добавлен в очередь или в библиотеку)
    bool duplicate = false;      ///< файл уже был импортирован ранее
    std::string message;         ///< сообщение для пользователя (в т. ч. причина ошибки)
};

/// Сводка по импорту группы файлов.
struct ImportSummary {
    std::vector<ImportResult> results;  ///< результат по каждому файлу (по порядку обработки)
    int measurements = 0;               ///< принято измерений
    int references = 0;                 ///< принято эталонов
    int errors = 0;                     ///< не принято (ошибка или неподдерживаемый формат)
    int duplicates = 0;                 ///< пропущено как дубликаты
};

/// Импорт файлов и каталогов в мост ядра.
///
/// Мост содержит один текущий образец, поэтому после импорта группы в нём
/// остаётся последний успешно загруженный профиль; очередь измерений и
/// библиотека эталонов живут в импортёре и не ограничены одним образцом.
class Importer {
public:
    /// Расширения файлов измерений (с точкой, в нижнем регистре).
    static const std::vector<std::string>& measurementExtensions();
    /// Расширения файлов эталонов (с точкой, в нижнем регистре).
    static const std::vector<std::string>& referenceExtensions();
    /// Определяет тип файла по расширению.
    /// @param path  путь к файлу
    /// @param kind  тип (заполняется при успехе)
    /// @return true, если расширение поддерживается
    static bool classify(const std::string& path, ImportKind& kind);
    /// Фильтр диалога открытия файла для данного типа.
    static QString dialogFilter(ImportKind kind);

    explicit Importer(Bridge& bridge);
    ~Importer();

    /// Отчёт о ходе импорта (процент выполнения и сообщение).
    using ProgressCallback = std::function<void(int percent, const std::string& message)>;
    /// Проверка отмены импорта: вызывается между файлами.
    using CancelCallback = std::function<bool()>;

    /// Импортирует файлы и каталоги.
    ///
    /// @param paths            пути (файлы или каталоги)
    /// @param recursive        обходить ли каталоги рекурсивно
    /// @param load_measurement загружать ли измерение в мост сразу. При
    ///        импорте в фоновой задаче мост трогает только поток окна, и
    ///        измерение загружается уже после завершения задачи.
    /// @param progress         отчёт о ходе импорта (необязательно)
    /// @param cancelled        проверка отмены между файлами (необязательно)
    /// @return сводка с результатом по каждому файлу
    ImportSummary importPaths(const std::vector<std::string>& paths, bool recursive,
                              bool load_measurement = true,
                              const ProgressCallback& progress = ProgressCallback(),
                              const CancelCallback& cancelled = CancelCallback());

    /// Очередь измерений: пути принятых профилей, в порядке импорта.
    const std::vector<std::string>& measurementQueue() const;
    /// Библиотека эталонов: фазы, принятые из CIF.
    const std::vector<PhaseModel>& referenceLibrary() const;
    /// Очищает очередь измерений, библиотеку эталонов и список дубликатов.
    void clear();
    /// Помечает файл как уже импортированный.
    ///
    /// Список восстанавливается при запуске окна из постоянной базы
    /// пользователя: тогда тот же файл после перезапуска считается
    /// дубликатом, а не новым файлом.
    void markImported(const std::string& path);
    /// Канонические пути уже импортированных файлов.
    const std::vector<std::string>& importedPaths() const { return imported_paths_; }

private:
    /// Импортирует один файл (файл уже проверен на существование).
    ImportResult importFile(const std::string& path, bool load_measurement);
    /// Раскрывает каталог в список файлов (с сортировкой по имени).
    std::vector<std::string> collectDirectory(const std::string& path, bool recursive) const;
    /// Канонический путь для сравнения (одинаковые файлы из разных папок — разные пути).
    static std::string canonicalPath(const std::string& path);
    /// Расширение файла в нижнем регистре (с точкой; пусто, если расширения нет).
    static std::string extensionOf(const std::string& path);

    Bridge& bridge_;
    std::vector<std::string> measurement_queue_;
    std::vector<PhaseModel> reference_library_;
    std::vector<std::string> reference_paths_;   ///< пути эталонов (параллельно библиотеке)
    std::vector<std::string> imported_paths_;    ///< канонические пути уже импортированных файлов
};

}  // namespace xrdqt
