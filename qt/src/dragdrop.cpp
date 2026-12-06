#include "dragdrop.hpp"

#include <algorithm>
#include <cctype>

#include <QDir>
#include <QDirIterator>
#include <QFileInfo>

namespace xrdqt {

namespace {

/// Расширения измерений: профили дифрактограмм.
const std::vector<std::string> kMeasurementExtensions = {".mdi", ".xy", ".dat", ".csv"};
/// Расширения эталонов: структуры CIF.
const std::vector<std::string> kReferenceExtensions = {".cif"};

/// Текст ошибки, если ядро не вернуло причину.
const char* const kUnknownError = "не удалось прочитать файл";

/// Список расширений через пробел — для сообщения об ошибке.
std::string joinExtensions(const std::vector<std::string>& extensions) {
    std::string out;
    for (std::size_t i = 0; i < extensions.size(); ++i) {
        if (i > 0) out += " ";
        out += extensions[i];
    }
    return out;
}

}  // namespace

// --- Поддерживаемые форматы --------------------------------------------------

const std::vector<std::string>& Importer::measurementExtensions() {
    return kMeasurementExtensions;
}

const std::vector<std::string>& Importer::referenceExtensions() {
    return kReferenceExtensions;
}

std::string Importer::extensionOf(const std::string& path) {
    const std::size_t slash = path.find_last_of("/\\");
    const std::size_t dot = path.find_last_of('.');
    if (dot == std::string::npos) return std::string();
    if (slash != std::string::npos && dot < slash) return std::string();
    std::string suffix = path.substr(dot);
    std::transform(suffix.begin(), suffix.end(), suffix.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return suffix;
}

bool Importer::classify(const std::string& path, ImportKind& kind) {
    const std::string suffix = extensionOf(path);
    for (const std::string& ext : kMeasurementExtensions) {
        if (suffix == ext) {
            kind = ImportKind::Measurement;
            return true;
        }
    }
    for (const std::string& ext : kReferenceExtensions) {
        if (suffix == ext) {
            kind = ImportKind::Reference;
            return true;
        }
    }
    return false;
}

QString Importer::dialogFilter(ImportKind kind) {
    const std::vector<std::string>& extensions =
        (kind == ImportKind::Reference) ? kReferenceExtensions : kMeasurementExtensions;
    QString patterns;
    for (std::size_t i = 0; i < extensions.size(); ++i) {
        if (i > 0) patterns += QLatin1Char(' ');
        patterns += QLatin1Char('*') + QString::fromStdString(extensions[i]);
    }
    if (kind == ImportKind::Reference) {
        return QStringLiteral("Эталоны CIF (%1);;Все файлы (*)").arg(patterns);
    }
    return QStringLiteral("Профили измерения (%1);;Все файлы (*)").arg(patterns);
}

// --- Импорт ------------------------------------------------------------------

Importer::Importer(Bridge& bridge) : bridge_(bridge) {}

Importer::~Importer() = default;

std::string Importer::canonicalPath(const std::string& path) {
    const QFileInfo info(QString::fromStdString(path));
    const QString canonical = info.canonicalFilePath();
    if (!canonical.isEmpty()) return canonical.toStdString();
    return info.absoluteFilePath().toStdString();
}

std::vector<std::string> Importer::collectDirectory(const std::string& path,
                                                    bool recursive) const {
    std::vector<std::string> files;
    const QDir root(QString::fromStdString(path));
    if (recursive) {
        QDirIterator it(root.absolutePath(), QDir::Files | QDir::Readable,
                        QDirIterator::Subdirectories);
        while (it.hasNext()) {
            it.next();
            files.push_back(it.filePath().toStdString());
        }
    } else {
        const QFileInfoList entries =
            root.entryInfoList(QDir::Files | QDir::Readable, QDir::Name);
        for (const QFileInfo& entry : entries) {
            files.push_back(entry.filePath().toStdString());
        }
    }
    std::sort(files.begin(), files.end());
    return files;
}

ImportResult Importer::importFile(const std::string& path, bool load_measurement) {
    ImportResult result;
    result.path = path;

    ImportKind kind = ImportKind::Measurement;
    if (!classify(path, kind)) {
        const std::string suffix = extensionOf(path);
        result.kind = kind;
        result.ok = false;
        result.message =
            suffix.empty()
                ? "файл без расширения: поддерживаются " +
                      joinExtensions(kMeasurementExtensions) + ", " +
                      joinExtensions(kReferenceExtensions)
                : "неподдерживаемый формат: " + suffix +
                      " (поддерживаются " + joinExtensions(kMeasurementExtensions) +
                      ", " + joinExtensions(kReferenceExtensions) + ")";
        return result;
    }
    result.kind = kind;

    const std::string canonical = canonicalPath(path);
    if (std::find(imported_paths_.begin(), imported_paths_.end(), canonical)
        != imported_paths_.end()) {
        result.ok = false;
        result.duplicate = true;
        result.message = "файл уже импортирован";
        return result;
    }

    if (kind == ImportKind::Measurement) {
        if (load_measurement) {
            // Профиль читается и кладётся в мост: мост хранит один текущий
            // образец.
            std::string error;
            if (!bridge_.loadProfile(path, error)) {
                result.ok = false;
                result.message = error.empty() ? kUnknownError : error;
                return result;
            }
            measurement_queue_.push_back(path);
            imported_paths_.push_back(canonical);
            result.ok = true;
            result.message = "профиль загружен: " +
                             std::to_string(bridge_.sample.x.size()) + " точек";
            return result;
        }
        // Профиль в мост не кладётся (импорт идёт в фоновой задаче, а мост
        // принадлежит потоку окна): проверяется только доступность файла.
        const QFileInfo info(QString::fromStdString(path));
        if (!info.isReadable()) {
            result.ok = false;
            result.message = "файл недоступен для чтения";
            return result;
        }
        measurement_queue_.push_back(path);
        // Пометка «импортирован» ставится после успешной загрузки профиля
        // (Importer::markImported): непрочитанный файл можно повторить.
        result.ok = true;
        result.message = "профиль принят в очередь (загрузится после импорта)";
        return result;
    }

    PhaseModel model;
    std::string error;
    if (!Bridge::loadCifReference(path, model, error)) {
        result.ok = false;
        result.message = error.empty() ? kUnknownError : error;
        return result;
    }
    // Фаза с тем же идентификатором заменяется: библиотека дополняется, а не
    // переполняется копиями.
    bool replaced = false;
    for (std::size_t i = 0; i < reference_library_.size(); ++i) {
        if (reference_library_[i].phase.phase_id == model.phase.phase_id) {
            reference_library_[i] = model;
            if (i < reference_paths_.size()) reference_paths_[i] = canonical;
            replaced = true;
            break;
        }
    }
    if (!replaced) {
        reference_library_.push_back(model);
        reference_paths_.push_back(canonical);
    }
    imported_paths_.push_back(canonical);
    result.ok = true;
    result.message = replaced
                         ? "фаза " + model.phase.phase_id + ": заменена в библиотеке"
                         : "фаза " + model.phase.phase_id + ": отражений " +
                               std::to_string(model.phase.hkl.size());
    return result;
}

ImportSummary Importer::importPaths(const std::vector<std::string>& paths,
                                     bool recursive,
                                     bool load_measurement,
                                     const ProgressCallback& progress,
                                     const CancelCallback& cancelled) {
    ImportSummary summary;
    // Список файлов готовится заранее: по нему считается доля выполнения и
    // проверяется отмена между файлами. Отмена кооперативная — она
    // проверяется между файлами, а не внутри чтения одного файла.
    std::vector<std::string> files;
    for (const std::string& raw : paths) {
        if (raw.empty()) continue;
        const QFileInfo info(QString::fromStdString(raw));
        if (!info.exists()) {
            ImportResult result;
            result.path = raw;
            result.kind = ImportKind::Measurement;
            result.ok = false;
            result.message = "файл не найден";
            summary.errors += 1;
            summary.results.push_back(result);
            continue;
        }
        if (!info.isDir()) {
            files.push_back(raw);
            continue;
        }
        // Каталог: раскрываем в список файлов и импортируем каждый.
        const std::vector<std::string> entries = collectDirectory(raw, recursive);
        if (entries.empty()) {
            ImportResult result;
            result.path = raw;
            result.kind = ImportKind::Measurement;
            result.ok = false;
            result.message = "в каталоге нет поддерживаемых файлов";
            summary.errors += 1;
            summary.results.push_back(result);
            continue;
        }
        files.insert(files.end(), entries.begin(), entries.end());
    }
    const std::size_t total = files.size();
    std::size_t done = 0;
    for (const std::string& file : files) {
        if (cancelled && cancelled()) return summary;
        const ImportResult result = importFile(file, load_measurement);
        if (result.duplicate) {
            summary.duplicates += 1;
        } else if (result.ok) {
            if (result.kind == ImportKind::Reference) {
                summary.references += 1;
            } else {
                summary.measurements += 1;
            }
        } else {
            summary.errors += 1;
        }
        summary.results.push_back(result);
        ++done;
        if (progress) {
            const int percent = total > 0
                                ? static_cast<int>(100.0 * static_cast<double>(done) /
                                                   static_cast<double>(total))
                                : 100;
            progress(percent, file);
        }
    }
    return summary;
}

void Importer::markImported(const std::string& path) {
    // Путь запоминается один раз: повторная пометка того же файла ничего
    // не меняет.
    const std::string canonical = canonicalPath(path);
    if (std::find(imported_paths_.begin(), imported_paths_.end(), canonical) !=
        imported_paths_.end()) {
        return;
    }
    imported_paths_.push_back(canonical);
}

const std::vector<std::string>& Importer::measurementQueue() const {
    return measurement_queue_;
}

const std::vector<PhaseModel>& Importer::referenceLibrary() const {
    return reference_library_;
}

void Importer::clear() {
    measurement_queue_.clear();
    reference_library_.clear();
    reference_paths_.clear();
    imported_paths_.clear();
}

}  // namespace xrdqt
