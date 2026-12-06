#pragma once

// Главное окно нативного приложения на Qt.
//
// Сценарий: открыть профиль (.mdi или .xy) → выбрать излучение →
// посчитать фон и поправить пики → оценить кандидатов по пробной
// подгонке → принять рекомендованную фазу → добавить следующую →
// уточнить → экспортировать отчёт.
//
// Все вычисления выполняет вычислительное ядро C++ (core/), окно только
// показывает результаты и передаёт параметры. Состояние образца хранится
// в Bridge::sample: это один и тот же набор данных для пробной оценки
// кандидатов и для итогового уточнения, поэтому любая правка (фон, пики,
// ширины, излучение, маска) одинаково влияет на оба расчёта, а прежние
// результаты помечаются устаревшими.
//
// Импорт файлов ведёт модуль импорта (dragdrop.hpp): один список
// поддерживаемых форматов для диалогов, перетаскивания и каталогов,
// результат по каждому файлу (ошибка, дубликат или принято) и очередь
// измерений. Тяжёлые операции ядра (уточнение, оценка кандидатов)
// выполняются в фоновой задаче (worker.hpp): окно показывает прогресс,
// задачу можно отменить, а на время её выполнения изменения образца,
// фона и набора фаз заблокированы (setBusy).

#include <QMainWindow>
#include <QString>

#include <functional>
#include <string>
#include <vector>

class QAction;
class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QLabel;
class QListWidget;
class QProgressBar;
class QPushButton;
class QSpinBox;
class QTextEdit;
class QTreeWidget;
class QTreeWidgetItem;

#include "core_bridge.hpp"
#include "dragdrop.hpp"
#include "panels/denoise_panel.hpp"
#include "panels/groups_panel.hpp"
#include "panels/phases_panel.hpp"
#include "panels/theory_panel.hpp"
#include "worker.hpp"

namespace xrdqt {

class PlotPanel;

/// Окно приложения.
class MainWindow : public QMainWindow {
    Q_OBJECT
public:
    explicit MainWindow(QWidget* parent = nullptr);
    ~MainWindow() override;

    /// Открывает профиль из командной строки.
    bool openProfile(const QString& path);
    /// Открывает модель фаз (JSON) и сразу уточняет образец.
    bool openPhaseModelFile(const QString& path);
    /// Открывает структуру (CIF) и добавляет её в список кандидатов.
    bool openCif(const QString& path);
    /// Сохраняет проект в указанный файл (тот же путь, что и меню «Файл»).
    bool saveProjectTo(const QString& path);
    /// Открывает проект из указанного файла (тот же путь, что и меню «Файл»).
    bool loadProjectFrom(const QString& path);

protected:
    void dragEnterEvent(QDragEnterEvent* event) override;
    void dropEvent(QDropEvent* event) override;
    void closeEvent(QCloseEvent* event) override;

private slots:
    void onOpenProfile();
    void onOpenPhaseModel();
    void onOpenDatabase();
    void onOpenCif();
    void onRefine();
    /// Совместная подгонка по всей кривой (фон → I_corr → I_smooth → пики →
    /// I_fit): показывает, как какая часть кривой описана одной компонентой,
    /// несколькими или неоднозначно.
    void onFitWholeCurve();
    /// Выбрана наблюдаемая группа: она выделяется на графике.
    void onGroupSelected(int index);
    /// Запрошены подробности группы: открывается карточка группы.
    void onGroupDetails(int index);
    void onEvaluateCandidates();
    void onEvaluateAllCandidates();
    void onAddActivePhase();
    void onAddPhaseToRefinement(const QString& phase_id);
    void onExportReport();
    void onSaveProject();
    void onLoadProject();
    void onAnchorsChanged();
    void onPeaksChanged();
    void onPeakSelected(int index, double two_theta_deg);
    void onPeakListRowChanged(int row);
    void onFwhmChanged(double value);
    void onRadiationChanged();
    void onBackgroundChanged();
    void onComputeBackground();
    void onSubtractBackgroundChanged(bool checked);
    void onWeightsChanged();
    void onMaskChanged();
    void onRefineCellChanged(bool checked);
    void onToggleAnchors(bool checked);
    void onTogglePeaks(bool checked);
    void onResetAnchors();
    void onResetManualPeaks();
    void onCandidateActivated(QTreeWidgetItem* item, int column);
    void onPhaseActivated(QTreeWidgetItem* item, int column);
    /// Снимает выбранную активную фазу и пересчитывает уточнение и список.
    void onRemovePhase(const QString& phase_id);

signals:
    /// Фоновая задача закончилась (ok = true — выполнена без ошибки).
    void backgroundTaskFinished(bool ok);

private:
    /// Вид выполняемой в фоне задачи.
    enum class TaskKind {
        None,        ///< задачи нет
        Refine,      ///< уточнение образца
        RefinePhase, ///< уточнение с новой активной фазой
        Rank,        ///< оценка отобранных кандидатов
        RankAll,     ///< оценка всех кандидатов пула
        RankOne,     ///< оценка одного кандидата
        Curve,       ///< совместная подгонка по всей кривой
        Import,      ///< импорт файлов и каталогов
    };

    void buildUi();
    void buildMenus();
    void refreshAll();
    void refreshPhaseList();
    void refreshCandidateList();
    void refreshPeakList();
    void refreshFileList();
    void showProperties(const QString& title, const QString& text);
    void setStatus(const QString& text);
    void applyRadiation();
    /// Передаёт панели теории спектр излучения образца (единый источник).
    void syncTheorySpectrum();
    void updateRadiationControls();
    void updateRadiationHint();
    void updateStaleHint();
    QString databasePath() const;
    QString phaseModelPath() const;
    /// Подробности по кандидату (видны и для отклонённых).
    QString candidateDetails(const std::string& phase_id) const;
    /// Свойства активной фазы: ячейка, объём, определимость, вклад.
    QString phaseDetails(const std::string& phase_id) const;
    /// Замечания к прочитанной модели фаз (конкретные причины).
    static QString describeWarnings(const std::vector<std::string>& warnings);
    /// Профиль текущего образца — для панелей шумоподавления и теории.
    xrd::Profile currentProfile() const;

    /// Показывает загруженный образец в элементах окна.
    void syncUiWithSample();
    /// Переносит настройки фона, весов и маски из состояния в элементы окна.
    void syncControlsFromSample();
    /// Импортирует файлы и каталоги: результат по каждому файлу.
    void importPaths(const std::vector<std::string>& paths, bool recursive);
    /// Показывает результат импорта по каждому файлу (ошибки, дубликаты).
    void showImportSummary(const ImportSummary& summary);
    /// Переносит библиотеку эталонов в пул кандидатов.
    void applyImportedReferences();
    /// Переносит пул кандидатов (база CSV + эталоны CIF) в мост.
    void applyReferencePool();
    /// Включает или выключает блокировку изменений образца, фона и фаз.
    void setBusy(bool busy);
    /// Запускает фоновую задачу с прогрессом и отменой.
    void startTask(TaskKind kind, const QString& title,
                   std::function<void(ProgressSink&)> job);
    /// Показывает результаты уточнения (метрики и массовые доли).
    void showRefinementResult();
    /// Подробности наблюдаемой группы: центры, высоты, ширины, площади,
    /// признаки надёжности и причина решения.
    QString groupDetails(int index) const;
    /// Показывает карточку выбранной группы.
    void showGroupDetails(int index);
    /// Вертикальное смещение разностной кривой для показа: половина
    /// максимального модуля остатка — иначе кривая слилась бы с нулём.
    double differenceOffsetValue() const;

    Bridge* bridge_ = nullptr;
    PlotPanel* plot_ = nullptr;
    PhasesPanel* phases_panel_ = nullptr;
    DenoisePanel* denoise_panel_ = nullptr;
    GroupsPanel* groups_panel_ = nullptr;
    TheoryPanel* theory_panel_ = nullptr;
    Importer* importer_ = nullptr;
    TaskRunner* runner_ = nullptr;
    QTreeWidget* candidate_tree_ = nullptr;
    QTextEdit* properties_ = nullptr;
    QLabel* sample_label_ = nullptr;
    QLabel* radiation_hint_ = nullptr;
    QLabel* stale_label_ = nullptr;
    QComboBox* radiation_mode_ = nullptr;
    QDoubleSpinBox* lambda1_ = nullptr;
    QDoubleSpinBox* lambda2_ = nullptr;
    QDoubleSpinBox* ratio_ = nullptr;
    QCheckBox* doublet_absolute_ = nullptr;
    QLabel* radiation_caveat_ = nullptr;
    QComboBox* background_method_ = nullptr;
    QSpinBox* background_degree_ = nullptr;
    QComboBox* interpolation_ = nullptr;
    QComboBox* boundary_ = nullptr;
    QCheckBox* subtract_background_ = nullptr;
    QCheckBox* edit_anchors_ = nullptr;
    QCheckBox* edit_peaks_ = nullptr;
    QDoubleSpinBox* fwhm_ = nullptr;
    QListWidget* peak_list_ = nullptr;
    QComboBox* weights_scheme_ = nullptr;
    QCheckBox* refine_cell_ = nullptr;
    QCheckBox* mask_enabled_ = nullptr;
    QDoubleSpinBox* mask_from_ = nullptr;
    QDoubleSpinBox* mask_to_ = nullptr;
    QListWidget* file_list_ = nullptr;
    QProgressBar* progress_ = nullptr;
    QPushButton* refine_button_ = nullptr;
    QPushButton* curve_button_ = nullptr;
    QPushButton* evaluate_button_ = nullptr;
    QPushButton* evaluate_all_button_ = nullptr;
    QPushButton* add_phase_button_ = nullptr;
    QPushButton* cancel_button_ = nullptr;
    QPushButton* compute_background_button_ = nullptr;
    QPushButton* export_button_ = nullptr;
    QPushButton* save_project_button_ = nullptr;
    QPushButton* reset_anchors_button_ = nullptr;
    QPushButton* reset_peaks_button_ = nullptr;
    QPushButton* undo_button_ = nullptr;
    QPushButton* load_project_button_ = nullptr;
    QAction* action_open_profile_ = nullptr;
    QAction* action_open_model_ = nullptr;
    QAction* action_open_database_ = nullptr;
    QAction* action_open_cif_ = nullptr;
    QAction* action_load_project_ = nullptr;
    QAction* action_compute_background_ = nullptr;
    QAction* action_reset_anchors_ = nullptr;
    QAction* action_reset_peaks_ = nullptr;
    QAction* action_residual_ = nullptr;
    QAction* action_decimation_ = nullptr;
    /// Кандидаты: база эталонов (CSV) и эталоны (CIF), загруженные импортёром.
    std::vector<PhaseModel> reference_pool_;
    /// Элементы и действия, блокируемые на время фоновой задачи.
    std::vector<QWidget*> locked_widgets_;
    std::vector<QAction*> locked_actions_;
    TaskKind task_kind_ = TaskKind::None;   ///< вид текущей фоновой задачи
    QString task_phase_id_;                  ///< фаза для оценки (TaskKind::RankOne)
    bool busy_ = false;                      ///< идёт ли фоновая задача
    bool anchors_before_busy_ = false;       ///< режим правки фона до задачи
    bool peaks_before_busy_ = false;         ///< режим правки пиков до задачи
    int selected_peak_ = -1;
    double selected_two_theta_ = 0.0;
    bool updating_fwhm_ = false;   ///< защита от обратной записи в поле FWHM
    QString last_profile_;
    QString last_project_;
    // Снимок состояния, для которого запущена текущая фоновая задача, и
    // результат этой задачи: ответ применяется только к тому же образцу и
    // той же ревизии настроек.
    xrdqt::TaskRequest task_request_;
    xrd::ProfileComputation task_computation_;
    xrd::RankingSession task_session_;
    /// Результат фонового импорта: сводка по каждому файлу.
    ImportSummary task_import_summary_;
};

}  // namespace xrdqt
