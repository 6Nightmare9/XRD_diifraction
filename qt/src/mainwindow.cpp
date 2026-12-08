#include "mainwindow.hpp"

#include "version.hpp"

#include <QAction>
#include <QActionGroup>
#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QDialog>
#include <QDialogButtonBox>
#include <QDragEnterEvent>
#include <QDropEvent>
#include <QFileDialog>
#include <QFileInfo>
#include <QFormLayout>
#include <QGroupBox>
#include <QHeaderView>
#include <QMimeData>
#include <QHBoxLayout>
#include <QLabel>
#include <QListWidget>
#include <QMenuBar>
#include <QMessageBox>
#include <QFrame>
#include <QProgressBar>
#include <QPushButton>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QScrollArea>
#include <QSplitter>
#include <QStatusBar>
#include <QTextEdit>
#include <QToolBar>
#include <QTreeWidget>
#include <QVBoxLayout>

#include "core_bridge.hpp"
#include "dragdrop.hpp"
#include "plotpanel.hpp"
#include "worker.hpp"

namespace xrdqt {

namespace {

/// Число с запятой в качестве десятичного разделителя (для интерфейса).
QString number(double value, int precision) {
    QString text = QString::number(value, 'f', precision);
    text.replace('.', ',');
    return text;
}

/// Склеивает список строк ядра в одну строку для показа.
QString joinStrings(const std::vector<std::string>& items,
                    const QString& separator = QStringLiteral(", ")) {
    QStringList result;
    for (const std::string& item : items) {
        result << QString::fromStdString(item);
    }
    return result.join(separator);
}

/// Список чисел через запятую.
QString numberList(const std::vector<double>& values, int precision) {
    QStringList parts;
    for (const double value : values) {
        parts << number(value, precision);
    }
    return parts.join(QStringLiteral(", "));
}

/// Подпись решения по кандидату.
QString decisionLabel(const QString& decision) {
    if (decision == QStringLiteral("recommended")) return QStringLiteral("рекомендована");
    if (decision == QStringLiteral("active")) return QStringLiteral("активна");
    if (decision == QStringLiteral("rejected")) return QStringLiteral("отклонена");
    if (decision == QStringLiteral("ambiguous")) return QStringLiteral("неоднозначно");
    return decision;
}

}  // namespace

MainWindow::MainWindow(QWidget* parent) : QMainWindow(parent) {
    bridge_ = new Bridge();
    // Импорт файлов: один список форматов для диалогов, перетаскивания и
    // каталогов; библиотека эталонов и очередь измерений живут в импортёре.
    importer_ = new xrdqt::Importer(*bridge_);
    // Фоновые задачи: уточнение и оценка кандидатов не блокируют окно.
    runner_ = new xrdqt::TaskRunner(this);
    setWindowTitle(tr("xrdtoolkit %1 — нативное окно")
                     .arg(QString::fromLatin1(XRD_APP_VERSION)));
    resize(1280, 860);
    setAcceptDrops(true);
    buildUi();
    buildMenus();

    // Ход фоновой задачи: процент и текст в строке состояния.
    connect(runner_, &xrdqt::TaskRunner::progress, this,
            [this](int percent, const QString& message) {
                progress_->setValue(percent);
                progress_->setVisible(true);
                setStatus(tr("Фоновая задача: %1 % — %2").arg(percent).arg(message));
            });
    // Завершение задачи: результат устаревшей задачи не трогает состояние.
    connect(runner_, &xrdqt::TaskRunner::finished, this,
            [this](quint64 generation, bool ok, const QString& error) {
                if (generation != runner_->generation()) return;
                progress_->setVisible(false);
                setBusy(false);
                const TaskKind kind = task_kind_;
                task_kind_ = TaskKind::None;
                if (!ok) {
                    if (error.contains(QString::fromUtf8("отменена"))) {
                        setStatus(tr("Задача отменена."));
                    } else {
                        setStatus(tr("Задача не выполнена: %1").arg(error));
                    }
                    refreshAll();
                    return;
                }
                switch (kind) {
                    case TaskKind::Refine: {
                        // Ответ применяется только к тому образцу и той ревизии
                        // настроек, для которых он был посчитан.
                        std::string error;
                        if (!bridge_->applyRefinement(task_request_, task_computation_,
                                                      error)) {
                            setStatus(tr("Результат не применён: %1")
                                          .arg(QString::fromStdString(error)));
                            refreshAll();
                            break;
                        }
                        showRefinementResult();
                        break;
                    }
                    case TaskKind::Curve: {
                        // Единый результат расчёта применяется только к тому
                        // же образцу и той же ревизии настроек.
                        std::string error;
                        if (!bridge_->applyCurve(task_request_, task_computation_,
                                                 error)) {
                            setStatus(tr("Результат не применён: %1")
                                          .arg(QString::fromStdString(error)));
                            refreshAll();
                            break;
                        }
                        refreshAll();
                        setStatus(tr("Совместная подгонка по всей кривой завершена: "
                                     "групп %1; решение по каждой группе — в панели "
                                     "«Наблюдаемые группы».")
                                      .arg(static_cast<int>(
                                          bridge_->sample.groups.size())));
                        break;
                    }
                    case TaskKind::RefinePhase:
                        showRefinementResult();
                        showProperties(tr("Активная фаза"),
                                       phaseDetails(task_phase_id_.toStdString()));
                        setStatus(tr("Фаза %1 добавлена в активный набор; уточнение "
                                     "выполнено совместно с ней.")
                                      .arg(task_phase_id_));
                        break;
                    case TaskKind::Rank:
                    case TaskKind::RankAll:
                    case TaskKind::RankOne: {
                        // Ответ применяется только к тому образцу и той ревизии
                        // настроек, для которых он был посчитан: поздняя
                        // оценка не должна попасть в другой образец.
                        std::string error;
                        if (!bridge_->applyRanking(task_request_, task_session_, error)) {
                            setStatus(tr("Результат не применён: %1")
                                          .arg(QString::fromStdString(error)));
                            refreshAll();
                            break;
                        }
                        refreshCandidateList();
                        if (kind == TaskKind::RankAll) {
                            setStatus(tr("Оценено кандидатов: %1 из %2 в базе")
                                          .arg(bridge_->sample.candidates.size())
                                          .arg(bridge_->sample.candidates_pool.size()));
                        } else if (kind == TaskKind::RankOne) {
                            showProperties(tr("Кандидат"),
                                           candidateDetails(task_phase_id_.toStdString()));
                            setStatus(tr("Кандидат %1 оценён").arg(task_phase_id_));
                        } else {
                            if (!bridge_->sample.candidates.empty()) {
                                const xrd::CandidateEvaluation& best =
                                    bridge_->sample.candidates.front();
                                showProperties(tr("Рекомендованная фаза"),
                                               candidateDetails(best.phase_id));
                            }
                            setStatus(tr("Оценено кандидатов: %1")
                                          .arg(bridge_->sample.candidates.size()));
                        }
                        break;
                    }
                    case TaskKind::Import: {
                        // Результат импорта применяется в потоке окна: сводка
                        // по каждому файлу и профиль в мост.
                        const ImportSummary summary = task_import_summary_;
                        showImportSummary(summary);
                        // Эталоны (CIF) переносятся в пул кандидатов.
                        applyImportedReferences();
                        refreshFileList();
                        // Мост хранит один образец: в нём остаётся последний
                        // принятый профиль — окно показывает именно его.
                        const ImportResult* last_measurement = nullptr;
                        for (const ImportResult& result : summary.results) {
                            if (result.kind == ImportKind::Measurement && result.ok) {
                                last_measurement = &result;
                            }
                        }
                        bool loaded = false;
                        if (last_measurement != nullptr) {
                            std::string error;
                            if (bridge_->loadProfile(last_measurement->path, error)) {
                                // Файл помечается импортированным только
                                // после успешной загрузки: непрочитанный
                                // файл можно повторить.
                                importer_->markImported(last_measurement->path);
                                loaded = true;
                            } else {
                                setStatus(tr("Профиль не загружен: %1")
                                              .arg(QString::fromStdString(error)));
                            }
                        }
                        if (loaded) {
                            syncUiWithSample();
                        } else {
                            refreshAll();
                        }
                        break;
                    }
                    case TaskKind::None:
                        refreshAll();
                        break;
                }
                emit backgroundTaskFinished(ok);
            });

    setStatus(tr("Откройте файл .mdi или .xy — перетащите его в окно или "
                 "воспользуйтесь меню «Файл»."));
}

MainWindow::~MainWindow() {
    // Фоновая задача должна закончиться до освобождения моста: поток
    // задачи работает с ним.
    delete runner_;
    // Импортёр ссылается на мост, поэтому удаляется раньше него.
    delete importer_;
    delete bridge_;
}

// --- Построение интерфейса ---------------------------------------------------

void MainWindow::buildUi() {
    plot_ = new PlotPanel(this);

    QSplitter* central = new QSplitter(Qt::Vertical, this);
    central->addWidget(plot_->widget());
    central->addWidget(plot_->differenceWidget());
    central->setStretchFactor(0, 3);
    central->setStretchFactor(1, 1);
    // Разностной кривой нужна читаемая высота: без минимума подписи осей
    // сжимаются в нечитаемую полосу.
    plot_->differenceWidget()->setMinimumHeight(200);
    setCentralWidget(central);

    // --- левая панель: образец, фазы, кандидаты ---
    QWidget* left = new QWidget(this);
    QVBoxLayout* left_layout = new QVBoxLayout(left);
    left_layout->setContentsMargins(6, 6, 6, 6);

    sample_label_ = new QLabel(tr("Образец не загружен"), left);
    sample_label_->setWordWrap(true);
    // Метки с переносом не должны требовать ширины по всему тексту: иначе
    // правая колонка растягивалась, и подписи кнопок уходили за её край.
    sample_label_->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
    left_layout->addWidget(sample_label_);

    // Очередь импортированных профилей: наполняется модулем импорта.
    left_layout->addWidget(new QLabel(tr("Файлы (очередь импорта)"), left));
    file_list_ = new QListWidget(left);
    file_list_->setMaximumHeight(90);
    file_list_->setToolTip(tr("Профили, принятые импортом. Мост хранит один "
                               "образец, поэтому в расчёте участвует последний "
                               "загруженный профиль."));
    left_layout->addWidget(file_list_);

    // Источник излучения — в левой панели: выбор излучения влияет на
    // теорию, поиск фаз и уточнение, поэтому он должен быть виден рядом с
    // образцом и кандидатами.
    //
    // Режимы выбираются явно:
    //   0 — λ из измерения (заголовок файла);
    //   1 — монохроматический Cu Kα1 (пресет);
    //   2 — дублет Cu Kα1/Kα2;
    //   3 — пользовательские параметры: две длины волн и отношение Iα2/Iα1.
    QGroupBox* radiation_box = new QGroupBox(tr("Источник излучения"), left);
    QFormLayout* radiation_layout = new QFormLayout(radiation_box);
    radiation_mode_ = new QComboBox(radiation_box);
    radiation_mode_->addItem(tr("λ из измерения (заголовок)"));
    radiation_mode_->addItem(tr("Cu Kα1 (пресет)"));
    radiation_mode_->addItem(tr("дублет Cu Kα1/Kα2"));
    radiation_mode_->addItem(tr("пользовательские параметры (λ₁, λ₂, Iα2/Iα1)"));
    radiation_layout->addRow(tr("Источник"), radiation_mode_);
    lambda1_ = new QDoubleSpinBox(radiation_box);
    lambda1_->setRange(0.1, 10.0);
    lambda1_->setDecimals(5);
    lambda1_->setValue(1.5406);
    lambda1_->setSuffix(tr(" Å"));
    radiation_layout->addRow(tr("λ₁"), lambda1_);
    lambda2_ = new QDoubleSpinBox(radiation_box);
    lambda2_->setRange(0.1, 10.0);
    lambda2_->setDecimals(5);
    lambda2_->setValue(1.5444);
    lambda2_->setSuffix(tr(" Å"));
    radiation_layout->addRow(tr("λ₂"), lambda2_);
    ratio_ = new QDoubleSpinBox(radiation_box);
    ratio_->setRange(0.0, 10.0);
    ratio_->setSingleStep(0.05);
    ratio_->setValue(0.5);
    ratio_->setToolTip(tr("Отношение интегральных интенсивностей "
                           "второй и первой компонент излучения: "
                           "I(Kα2)/I(Kα1)."));
    radiation_layout->addRow(tr("I(λ₂)/I(λ₁)"), ratio_);
    doublet_absolute_ = new QCheckBox(
        tr("дублет по абсолютным линиям Cu (1,5406 / 1,54439 Å)"), radiation_box);
    doublet_absolute_->setToolTip(
        tr("По умолчанию линии дублета выводятся из эффективной длины волны "
           "заголовка: взвешенное среднее линий совпадает с измеренным."));
    radiation_layout->addRow(doublet_absolute_);
    radiation_hint_ = new QLabel(tr("Излучение не выбрано"), radiation_box);
    radiation_hint_->setWordWrap(true);
    radiation_hint_->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
    radiation_layout->addRow(radiation_hint_);
    radiation_caveat_ = new QLabel(QString(), radiation_box);
    radiation_caveat_->setWordWrap(true);
    // Метка с переносом не должна требовать ширины по всему тексту: иначе
    // колонка растягивалась, и подписи кнопок уходили за её край.
    radiation_caveat_->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
    radiation_caveat_->setStyleSheet(QStringLiteral("color: #7a4a00;"));
    radiation_layout->addRow(radiation_caveat_);
    left_layout->addWidget(radiation_box);

    // Панель фаз: свойства активных фаз и добавление следующей фазы в
    // уточнение (после добавления оставшиеся кандидаты оцениваются заново).
    phases_panel_ = new PhasesPanel(left);
    left_layout->addWidget(phases_panel_, 2);

    left_layout->addWidget(new QLabel(tr("Кандидаты базы"), left));
    candidate_tree_ = new QTreeWidget(left);
    candidate_tree_->setColumnCount(8);
    candidate_tree_->setHeaderLabels({tr("Кандидат"), tr("ΔRwp, п.п."), tr("Решение"),
                                      tr("Ожид. линий"), tr("Совп."),
                                      tr("Без пика"), tr("Необъясн."),
                                      tr("Источник")});
    candidate_tree_->header()->setStretchLastSection(true);
    // Карточка кандидата раскрывается: под строкой видны конкретные линии
    // с положением и отклонением.
    candidate_tree_->setRootIsDecorated(true);
    connect(candidate_tree_, &QTreeWidget::itemDoubleClicked, this,
            [this](QTreeWidgetItem* item, int column) {
                onCandidateActivated(item, column);
            });
    left_layout->addWidget(candidate_tree_, 1);

    // --- правая панель: свойства и инструменты ---
    QWidget* right = new QWidget(this);
    QVBoxLayout* right_layout = new QVBoxLayout(right);
    right_layout->setContentsMargins(6, 6, 6, 6);

    properties_ = new QTextEdit(right);
    properties_->setReadOnly(true);
    properties_->setMinimumHeight(150);
    right_layout->addWidget(properties_);

    QGroupBox* background_box = new QGroupBox(tr("Фон"), right);
    QFormLayout* background_layout = new QFormLayout(background_box);
    background_method_ = new QComboBox(background_box);
    background_method_->addItems({QStringLiteral("polynomial"),
                                  QStringLiteral("snip"),
                                  QStringLiteral("manual")});
    background_layout->addRow(tr("Метод"), background_method_);
    background_degree_ = new QSpinBox(background_box);
    background_degree_->setRange(1, 16);
    background_degree_->setValue(8);
    background_layout->addRow(tr("Степень полинома"), background_degree_);
    interpolation_ = new QComboBox(background_box);
    interpolation_->addItems({QStringLiteral("pchip"), QStringLiteral("cubic"),
                               QStringLiteral("linear")});
    background_layout->addRow(tr("Сплайн"), interpolation_);
    boundary_ = new QComboBox(background_box);
    boundary_->addItems({QStringLiteral("clamp"), QStringLiteral("extrapolate")});
    background_layout->addRow(tr("Границы"), boundary_);
    edit_anchors_ = new QCheckBox(tr("Править опорные точки (мышь)"), background_box);
    background_layout->addRow(edit_anchors_);
    reset_anchors_button_ = new QPushButton(tr("Сбросить опорные точки"),
                                              background_box);
    background_layout->addRow(reset_anchors_button_);
    compute_background_button_ = new QPushButton(tr("Определить фон"),
                                                 background_box);
    background_layout->addRow(compute_background_button_);
    subtract_background_ = new QCheckBox(tr("Вычесть фон"), background_box);
    background_layout->addRow(subtract_background_);
    right_layout->addWidget(background_box);

    QGroupBox* peaks_box = new QGroupBox(tr("Пики"), right);
    QFormLayout* peaks_layout = new QFormLayout(peaks_box);
    edit_peaks_ = new QCheckBox(tr("Править пики (мышь)"), peaks_box);
    peaks_layout->addRow(edit_peaks_);
    peak_list_ = new QListWidget(peaks_box);
    peak_list_->setMinimumHeight(110);
    peaks_layout->addRow(peak_list_);
    fwhm_ = new QDoubleSpinBox(peaks_box);
    fwhm_->setRange(0.001, 10.0);
    fwhm_->setSingleStep(0.005);
    fwhm_->setDecimals(4);
    fwhm_->setSuffix(tr("° 2θ"));
    peaks_layout->addRow(tr("FWHM выбранного пика"), fwhm_);
    reset_peaks_button_ = new QPushButton(tr("Сбросить ручные пики"), peaks_box);
    peaks_layout->addRow(reset_peaks_button_);
    right_layout->addWidget(peaks_box);

    // Наблюдаемые группы: по каждой группе видно решение (одна компонента,
    // несколько компонент, неоднозначно) и причину. Панель показывает
    // результаты ядра и ничего не считает сама.
    QGroupBox* groups_box = new QGroupBox(tr("Наблюдаемые группы"), right);
    QVBoxLayout* groups_layout = new QVBoxLayout(groups_box);
    groups_panel_ = new GroupsPanel(groups_box);
    groups_panel_->setMinimumHeight(220);
    groups_layout->addWidget(groups_panel_);
    right_layout->addWidget(groups_box);

    QGroupBox* analysis_box = new QGroupBox(tr("Анализ"), right);
    QFormLayout* analysis_layout = new QFormLayout(analysis_box);
    weights_scheme_ = new QComboBox(analysis_box);
    weights_scheme_->addItem(tr("равные веса"));
    weights_scheme_->addItem(tr("по 1/σ² (если есть σ)"));
    analysis_layout->addRow(tr("Веса"), weights_scheme_);
    refine_cell_ = new QCheckBox(tr("Уточнять параметры решётки (ячейки) фаз"), analysis_box);
    refine_cell_->setToolTip(
        tr("Если включено, уточняются независимые параметры решётки каждой "
           "активной фазы (для гексагональной системы — a и c, для кубической — a). "
           "Начальные значения берутся из файла CIF или ручного ввода, конечные "
           "показываются в карточке фазы вместе со статусом."));
    analysis_layout->addRow(refine_cell_);
    mask_enabled_ = new QCheckBox(tr("Ограничить диапазон 2θ (маска)"), analysis_box);
    analysis_layout->addRow(mask_enabled_);
    mask_from_ = new QDoubleSpinBox(analysis_box);
    mask_from_->setRange(0.0, 200.0);
    mask_from_->setDecimals(3);
    mask_from_->setValue(10.0);
    mask_from_->setSuffix(tr("° 2θ"));
    analysis_layout->addRow(tr("Маска от"), mask_from_);
    mask_to_ = new QDoubleSpinBox(analysis_box);
    mask_to_->setRange(0.0, 200.0);
    mask_to_->setDecimals(3);
    mask_to_->setValue(80.0);
    mask_to_->setSuffix(tr("° 2θ"));
    analysis_layout->addRow(tr("Маска до"), mask_to_);
    right_layout->addWidget(analysis_box);

    // Панели готовятся другими модулями (шумоподавление и теоретическая
    // дифрактограмма): здесь они подключены к состоянию образца.
    denoise_panel_ = new DenoisePanel(right);
    right_layout->addWidget(denoise_panel_);
    theory_panel_ = new TheoryPanel(right);
    right_layout->addWidget(theory_panel_);

    QGroupBox* actions_box = new QGroupBox(tr("Действия"), right);
    QVBoxLayout* actions_layout = new QVBoxLayout(actions_box);
    refine_button_ = new QPushButton(tr("Уточнить"), actions_box);
    curve_button_ = new QPushButton(tr("Совместная подгонка по всей кривой"),
                                     actions_box);
    curve_button_->setToolTip(
        tr("Совместная подгонка компонент по ВСЕЙ кривой: фон → вычитание "
           "фона → сглаживание → поиск пиков → подгонка. Показывает, какие "
           "участки кривой описаны одной компонентой, несколькими или "
           "оставлены неоднозначными."));
    evaluate_button_ = new QPushButton(tr("Оценить кандидатов"), actions_box);
    evaluate_all_button_ = new QPushButton(tr("Оценить всех кандидатов"),
                                           actions_box);
    add_phase_button_ = new QPushButton(tr("Добавить как активную фазу"),
                                        actions_box);
    cancel_button_ = new QPushButton(tr("Отменить задачу"), actions_box);
    cancel_button_->setEnabled(false);
    cancel_button_->setToolTip(tr("Прервать фоновую задачу: уточнение или "
                                  "оценку кандидатов."));
    save_project_button_ = new QPushButton(tr("Сохранить проект…"), actions_box);
    load_project_button_ = new QPushButton(tr("Загрузить проект…"),
                                                        actions_box);
    export_button_ = new QPushButton(tr("Экспорт отчёта…"), actions_box);
    actions_layout->addWidget(refine_button_);
    actions_layout->addWidget(curve_button_);
    actions_layout->addWidget(evaluate_button_);
    actions_layout->addWidget(evaluate_all_button_);
    actions_layout->addWidget(add_phase_button_);
    actions_layout->addWidget(cancel_button_);
    actions_layout->addWidget(save_project_button_);
    actions_layout->addWidget(load_project_button_);
    actions_layout->addWidget(export_button_);
    undo_button_ = new QPushButton(tr("Отменить правку"), actions_box);
    undo_button_->setToolTip(tr("Вернуть состояние до последней ручной правки "
                                "опорных точек или пиков."));
    actions_layout->addWidget(undo_button_);
    right_layout->addWidget(actions_box);
    right_layout->addStretch(1);

    // Правая колонка — в прокручиваемой области: при стандартном размере
    // окна (1280×860) панели «Шумоподавление», «Теоретическая дифрактограмма»
    // и «Действия» не помещались и были недостижимы.
    QScrollArea* right_scroll = new QScrollArea(this);
    right_scroll->setWidgetResizable(true);
    right_scroll->setFrameShape(QFrame::NoFrame);
    right_scroll->setWidget(right);
    right_scroll->setMinimumWidth(340);
    right_scroll->setMaximumWidth(560);
    // Горизонтальная прокрутка не нужна: содержимое переносится по словам.
    // Горизонтальная прокрутка доступна: при 1280×800 содержимое шире
    // вьюпорта, и подписи кнопок уходили за край (кнопки выглядели пустыми).
    right_scroll->setHorizontalScrollBarPolicy(Qt::ScrollBarAsNeeded);

    QSplitter* side = new QSplitter(Qt::Horizontal, this);
    side->addWidget(left);
    side->addWidget(central);
    side->addWidget(right_scroll);
    side->setStretchFactor(0, 0);
    side->setStretchFactor(1, 1);
    side->setStretchFactor(2, 0);
    side->setSizes({270, 700, 340});
    left->setMinimumWidth(220);
    // Графику нужна минимальная ширина: иначе он схлопывается в узкую
    // полосу, и профиль в нём нечитаем.
    central->setMinimumWidth(430);
    setCentralWidget(side);

    stale_label_ = new QLabel(tr(""), this);
    stale_label_->setStyleSheet(QStringLiteral("color: #a03000;"));
    statusBar()->addPermanentWidget(stale_label_);

    // Прогресс фоновой задачи: виден только во время её выполнения.
    progress_ = new QProgressBar(this);
    progress_->setRange(0, 100);
    progress_->setFixedWidth(160);
    progress_->setVisible(false);
    statusBar()->addPermanentWidget(progress_);

    connect(refine_button_, &QPushButton::clicked, this, &MainWindow::onRefine);
    connect(curve_button_, &QPushButton::clicked, this, &MainWindow::onFitWholeCurve);
    connect(evaluate_button_, &QPushButton::clicked, this,
            &MainWindow::onEvaluateCandidates);
    connect(evaluate_all_button_, &QPushButton::clicked, this,
            &MainWindow::onEvaluateAllCandidates);
    connect(add_phase_button_, &QPushButton::clicked, this, &MainWindow::onAddActivePhase);
    connect(cancel_button_, &QPushButton::clicked, this, [this]() {
        if (!runner_->busy()) return;
        runner_->cancel();
        setStatus(tr("Задача прерывается…"));
    });
    connect(export_button_, &QPushButton::clicked, this, &MainWindow::onExportReport);
    connect(undo_button_, &QPushButton::clicked, this, [this]() {
        std::string error;
        if (!bridge_->undoLastEdit(error)) {
            showProperties(tr("Отмена правки"),
                           tr("Отменять нечего: ручных правок не было."));
            return;
        }
        bridge_->markStale("отменена ручная правка");
        showProperties(tr("Отмена правки"),
                       tr("Последняя ручная правка отменена."));
        refreshAll();
    });
    connect(save_project_button_, &QPushButton::clicked, this,
            &MainWindow::onSaveProject);
    connect(load_project_button_, &QPushButton::clicked, this,
            &MainWindow::onLoadProject);
    connect(reset_anchors_button_, &QPushButton::clicked, this,
            &MainWindow::onResetAnchors);
    connect(reset_peaks_button_, &QPushButton::clicked, this,
            &MainWindow::onResetManualPeaks);
    connect(compute_background_button_, &QPushButton::clicked, this,
            &MainWindow::onComputeBackground);
    connect(radiation_mode_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onRadiationChanged);
    connect(lambda1_, qOverload<double>(&QDoubleSpinBox::valueChanged), this,
            &MainWindow::onRadiationChanged);
    connect(lambda2_, qOverload<double>(&QDoubleSpinBox::valueChanged), this,
            &MainWindow::onRadiationChanged);
    connect(ratio_, qOverload<double>(&QDoubleSpinBox::valueChanged), this,
            &MainWindow::onRadiationChanged);
    connect(doublet_absolute_, &QCheckBox::toggled, this,
            &MainWindow::onRadiationChanged);
    connect(background_method_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onBackgroundChanged);
    connect(background_degree_, qOverload<int>(&QSpinBox::valueChanged), this,
            &MainWindow::onBackgroundChanged);
    connect(interpolation_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onBackgroundChanged);
    connect(boundary_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onBackgroundChanged);
    connect(subtract_background_, &QCheckBox::toggled, this,
            &MainWindow::onSubtractBackgroundChanged);
    connect(weights_scheme_, qOverload<int>(&QComboBox::currentIndexChanged), this,
            &MainWindow::onWeightsChanged);
    connect(refine_cell_, &QCheckBox::toggled, this, &MainWindow::onRefineCellChanged);
    connect(mask_enabled_, &QCheckBox::toggled, this, &MainWindow::onMaskChanged);
    connect(mask_from_, qOverload<double>(&QDoubleSpinBox::valueChanged), this,
            &MainWindow::onMaskChanged);
    connect(mask_to_, qOverload<double>(&QDoubleSpinBox::valueChanged), this,
            &MainWindow::onMaskChanged);
    connect(edit_anchors_, &QCheckBox::toggled, this, &MainWindow::onToggleAnchors);
    connect(edit_peaks_, &QCheckBox::toggled, this, &MainWindow::onTogglePeaks);
    connect(peak_list_, &QListWidget::currentRowChanged, this,
            &MainWindow::onPeakListRowChanged);
    connect(fwhm_, qOverload<double>(&QDoubleSpinBox::valueChanged), this,
            &MainWindow::onFwhmChanged);
    connect(phases_panel_, &PhasesPanel::phaseAddRequested, this,
            &MainWindow::onAddPhaseToRefinement);
    connect(phases_panel_, &PhasesPanel::phaseRemoveRequested, this,
            &MainWindow::onRemovePhase);
    connect(phases_panel_, &PhasesPanel::phaseSelected, this,
            [this](const QString& phase_id) {
                showProperties(tr("Активная фаза"),
                               phaseDetails(phase_id.toStdString()));
            });
    connect(denoise_panel_, &DenoisePanel::applied, this,
            [this](const xrd::DenoiseResult& result) {
                Q_UNUSED(result)
                // Настройки фильтра идут в расчёт: сглаженный сигнал
                // используется для поиска пиков, уточнение — по исходному.
                bridge_->setDenoiseOptions(denoise_panel_->options());
                std::string error;
                if (!bridge_->recompute(error)) {
                    showProperties(tr("Шумоподавление"),
                                   tr("Не удалось пересчитать образец: %1")
                                       .arg(QString::fromStdString(error)));
                    return;
                }
                showProperties(tr("Шумоподавление"),
                               tr("Оценка шума после подавления: %1\n"
                                  "Окно сглаживания: %2 точек.\n"
                                  "По сглаженному сигналу ищутся пики; уточнение "
                                  "выполняется по исходным наблюдениям.")
                                   .arg(denoise_panel_->noiseSigma(), 0, 'f', 4)
                                   .arg(denoise_panel_->windowPointsUsed()));
                bridge_->markStale("применено шумоподавление");
                refreshAll();
            });
    connect(denoise_panel_, &DenoisePanel::reset, this, [this]() {
        // Сброс возвращает исходный сигнал и стандартные настройки фильтра.
        xrd::DenoiseOptions options;
        options.enabled = false;
        bridge_->setDenoiseOptions(options);
        std::string error;
        if (!bridge_->recompute(error)) {
            showProperties(tr("Шумоподавление"),
                           tr("Не удалось пересчитать образец: %1")
                               .arg(QString::fromStdString(error)));
            return;
        }
        bridge_->markStale("сброшено шумоподавление");
        refreshAll();
    });
    connect(theory_panel_, &TheoryPanel::calculated, this,
            [this](const xrd::TheoryResult& result) {
                Q_UNUSED(result)
                showProperties(tr("Теоретическая дифрактограмма"),
                               tr("Дифрактограмма рассчитана. Добавьте её в "
                                  "кандидаты кнопкой панели."));
            });
    // Наложение теории на измерение: сигнал панели был не подключён, и
    // кнопка «Наложить на эксперимент» ничего не рисовала.
    connect(theory_panel_, &TheoryPanel::overlayApplied, this,
            [this](double scale, const xrd::TheoryResult& result) {
                plot_->setTheoryProfile(result.two_theta_deg, result.profile, scale);
                showProperties(tr("Теоретическая дифрактограмма"),
                               tr("Теория наложена на измерение.\n"
                                  "Коэффициент наложения: %1")
                                   .arg(scale, 0, 'f', 6));
            });
    // Фаза из панели теории в пул кандидатов: сигнал был не подключён,
    // и кнопка «Добавить в кандидаты» ничего не добавляла.
    connect(theory_panel_, &TheoryPanel::phaseReady, this,
            [this](const xrd::ReferencePhase& phase) {
                xrdqt::PhaseModel model;
                model.phase = phase;
                model.label = phase.name;
                reference_pool_.push_back(model);
                applyReferencePool();
                refreshCandidateList();
                showProperties(tr("Теоретическая дифрактограмма"),
                               tr("Фаза %1 добавлена в кандидаты.")
                                   .arg(QString::fromStdString(phase.name)));
            });
    connect(groups_panel_, &GroupsPanel::groupSelected, this,
            &MainWindow::onGroupSelected);
    connect(groups_panel_, &GroupsPanel::groupDetailsRequested, this,
            &MainWindow::onGroupDetails);
    connect(plot_, &PlotPanel::anchorsChanged, this, &MainWindow::onAnchorsChanged);
    connect(plot_, &PlotPanel::peaksChanged, this, &MainWindow::onPeaksChanged);
    connect(plot_, &PlotPanel::peakSelected, this, &MainWindow::onPeakSelected);

    // Пока идёт фоновая задача, менять образец, фон и набор фаз нельзя:
    // мостом в это время владеет поток задачи.
    locked_widgets_ = {radiation_mode_,      lambda1_,
                       lambda2_,             ratio_,
                       doublet_absolute_,
                       background_method_,   background_degree_,
                       interpolation_,       boundary_,
                       subtract_background_, edit_anchors_,
                       edit_peaks_,          fwhm_,
                       weights_scheme_,      mask_enabled_,
                       refine_cell_,
                       mask_from_,           mask_to_,
                       refine_button_,       curve_button_,
                       evaluate_button_,
                       evaluate_all_button_, add_phase_button_,
                       export_button_,       save_project_button_,
                       load_project_button_,
                       candidate_tree_};
    // Панель фаз на время фоновой задачи тоже блокируется: мостом в это
    // время владеет поток задачи.
    locked_widgets_.push_back(phases_panel_);
}

void MainWindow::buildMenus() {
    // Список поддерживаемых форматов берётся у модуля импорта: меню и
    // диалог открытия не расходятся.
    QString measurement_formats;
    for (const std::string& extension : xrdqt::Importer::measurementExtensions()) {
        if (!measurement_formats.isEmpty()) measurement_formats += QLatin1Char(' ');
        measurement_formats += QString::fromStdString(extension);
    }

    QMenu* file_menu = menuBar()->addMenu(tr("Файл"));
    action_open_profile_ = file_menu->addAction(
        tr("Открыть профиль (%1)…").arg(measurement_formats), this,
        &MainWindow::onOpenProfile);
    action_open_model_ = file_menu->addAction(tr("Открыть модель фаз (JSON)…"), this,
                                              &MainWindow::onOpenPhaseModel);
    action_open_database_ = file_menu->addAction(tr("Открыть базу эталонов (CSV)…"), this,
                                                  &MainWindow::onOpenDatabase);
    action_open_cif_ = file_menu->addAction(tr("Открыть структуру (CIF)…"), this,
                                            &MainWindow::onOpenCif);
    file_menu->addSeparator();
    file_menu->addAction(tr("Сохранить проект…"), this, &MainWindow::onSaveProject);
    action_load_project_ = file_menu->addAction(tr("Загрузить проект…"), this,
                                                 &MainWindow::onLoadProject);
    file_menu->addSeparator();
    file_menu->addAction(tr("Экспорт отчёта…"), this, &MainWindow::onExportReport);
    file_menu->addSeparator();
    file_menu->addAction(tr("Выход"), this, &QWidget::close);

    QMenu* edit_menu = menuBar()->addMenu(tr("Правка"));
    action_compute_background_ = edit_menu->addAction(tr("Определить фон"), this,
                                                       &MainWindow::onComputeBackground);
    action_reset_anchors_ = edit_menu->addAction(tr("Сбросить опорные точки фона"), this,
                                                  &MainWindow::onResetAnchors);
    action_reset_peaks_ = edit_menu->addAction(tr("Сбросить ручные пики"), this,
                                                &MainWindow::onResetManualPeaks);

    QMenu* view_menu = menuBar()->addMenu(tr("Вид"));
    QAction* difference = view_menu->addAction(tr("Разностная кривая"));
    difference->setCheckable(true);
    // Разностная кривая показывается по умолчанию: она и есть главный
    // инструмент оценки качества подгонки (как в Jana2006).
    difference->setChecked(true);
    connect(difference, &QAction::toggled, this, [this](bool checked) {
        plot_->setDifferenceVisible(checked);
    });
    // Масштаб и смещение разностной кривой — только для показа: на расчёт,
    // на остаток и на экспорт отчёта они не влияют.
    QMenu* difference_menu = view_menu->addMenu(tr("Разностная кривая: масштаб"));
    const double kScales[] = {1.0, 2.0, 5.0, 10.0};
    for (const double scale : kScales) {
        QAction* item = difference_menu->addAction(tr("×%1").arg(scale, 0, 'g', 3));
        item->setCheckable(true);
        item->setChecked(scale == 1.0);
        connect(item, &QAction::triggered, this, [this, scale]() {
            plot_->setDifferenceScale(scale);
        });
        QActionGroup* group = new QActionGroup(this);
        group->addAction(item);
        group->setExclusive(true);
    }
    QAction* offset_up = view_menu->addAction(tr("Разностная кривая: смещение вверх"));
    offset_up->setCheckable(true);
    offset_up->setToolTip(tr("Вертикальное смещение разностной кривой для "
                             "показа; остаток в отчёте не меняется."));
    connect(offset_up, &QAction::toggled, this, [this](bool checked) {
        plot_->setDifferenceOffset(checked ? differenceOffsetValue() : 0.0);
    });
    // Остаток ΔI = Iнабл − Iрасч: отдельная кривая на собственной оси.
    action_residual_ = view_menu->addAction(tr("Остаток ΔI = Iнабл − Iрасч"));
    action_residual_->setCheckable(true);
    action_residual_->setToolTip(tr("Кривая остатка на правой оси; на расчёт "
                                    "и на экспорт отчёта не влияет."));
    connect(action_residual_, &QAction::toggled, this, [this](bool checked) {
        plot_->setResidualVisible(checked);
    });
    // Прореживание экранной кривой: расчёт идёт по полному набору точек.
    action_decimation_ = view_menu->addAction(tr("Прореживать экранную кривую"));
    action_decimation_->setCheckable(true);
    action_decimation_->setToolTip(tr("Прореживание применяется только при "
                                      "отрисовке: расчёт и отчёт работают с "
                                      "полным набором точек."));
    connect(action_decimation_, &QAction::toggled, this, [this](bool checked) {
        plot_->setDecimationEnabled(checked);
    });

    // Что показывать основной кривой: исходное измерение с фоном или
    // обработанный эксперимент (сигнал за вычетом фона). Переключение —
    // ТОЛЬКО показ: значения интенсивностей и расчёт от него не зависят.
    QMenu* display_menu = view_menu->addMenu(tr("Основная кривая"));
    QAction* measured_action = display_menu->addAction(tr("Измерение с фоном"));
    measured_action->setCheckable(true);
    measured_action->setChecked(true);
    QAction* corrected_action =
        display_menu->addAction(tr("Обработанный эксперимент (I_corr)"));
    corrected_action->setCheckable(true);
    connect(measured_action, &QAction::triggered, this,
            [this, measured_action, corrected_action]() {
                plot_->setDisplayMode(xrdqt::DisplayMode::Measured);
                measured_action->setChecked(true);
                corrected_action->setChecked(false);
            });
    connect(corrected_action, &QAction::triggered, this,
            [this, measured_action, corrected_action]() {
                plot_->setDisplayMode(xrdqt::DisplayMode::Corrected);
                measured_action->setChecked(false);
                corrected_action->setChecked(true);
            });
    // Наложение точек I_corr на обработанный эксперимент — тоже только
    // показ: численный фильтр от него не зависит.
    QAction* corrected_points = view_menu->addAction(tr("Точки I_corr"));
    corrected_points->setCheckable(true);
    corrected_points->setToolTip(tr("Наложить точки сигнала за вычетом фона "
                                    "на обработанный эксперимент. На расчёт и "
                                    "на экспорт отчёта не влияет."));
    connect(corrected_points, &QAction::toggled, this, [this](bool checked) {
        plot_->setCorrectedPointsVisible(checked);
    });
    // Какой остаток показывает разностная кривая: по измерению (ΔI_raw) или
    // по обработанной кривой (ΔI_smooth).
    QMenu* difference_kind_menu =
        view_menu->addMenu(tr("Разностная кривая: остаток"));
    QAction* raw_kind = difference_kind_menu->addAction(tr("ΔI_raw (по измерению)"));
    raw_kind->setCheckable(true);
    raw_kind->setChecked(true);
    QAction* smooth_kind =
        difference_kind_menu->addAction(tr("ΔI_smooth (по обработанной кривой)"));
    smooth_kind->setCheckable(true);
    connect(raw_kind, &QAction::triggered, this, [this, raw_kind, smooth_kind]() {
        plot_->setDifferenceResidualKind("raw");
        raw_kind->setChecked(true);
        smooth_kind->setChecked(false);
    });
    connect(smooth_kind, &QAction::triggered, this,
            [this, raw_kind, smooth_kind]() {
                plot_->setDifferenceResidualKind("smooth");
                raw_kind->setChecked(false);
                smooth_kind->setChecked(true);
            });

    // Действия, меняющие образец, фон или набор фаз, на время фоновой
    // задачи блокируются.
    locked_actions_ = {action_open_profile_, action_open_model_,
                       action_open_database_, action_open_cif_,
                       action_load_project_, action_compute_background_,
                       action_reset_anchors_, action_reset_peaks_};
}

// --- Открытие файлов ---------------------------------------------------------

double MainWindow::differenceOffsetValue() const {
    // Смещение поднимает кривую над нулевой линией: берётся половина
    // максимального модуля остатка. На экспорт отчёта это не влияет.
    if (bridge_ == nullptr) return 0.0;
    double limit = 0.0;
    for (const double value : bridge_->sample.refinement.residual) {
        if (!std::isfinite(value)) continue;
        limit = std::max(limit, std::fabs(value));
    }
    return 0.5 * limit;
}

bool MainWindow::openProfile(const QString& path) {
    std::string error;
    if (!bridge_->loadProfile(path.toStdString(), error)) {
        QMessageBox::warning(this, tr("Не удалось открыть профиль"),
                             QString::fromStdString(error));
        return false;
    }
    last_profile_ = path;
    syncUiWithSample();
    setStatus(tr("Профиль загружен: %1").arg(QFileInfo(path).fileName()));
    return true;
}

void MainWindow::onOpenProfile() {
    const QString path = QFileDialog::getOpenFileName(
        this, tr("Открыть профиль"), QString(),
        xrdqt::Importer::dialogFilter(xrdqt::ImportKind::Measurement));
    if (path.isEmpty()) return;
    // Открытие через модуль импорта: файл попадает в очередь измерений,
    // а результат сообщается тем же способом, что и при перетаскивании.
    importPaths({path.toStdString()}, false);
}

/// Замечания к прочитанной модели фаз: конкретные причины, а не общие слова.
QString MainWindow::describeWarnings(const std::vector<std::string>& warnings) {
    if (warnings.empty()) return QString();
    QStringList parts;
    for (const std::string& warning : warnings) {
        parts << QString::fromStdString(warning);
    }
    return tr("замечания к модели фаз: %1").arg(parts.join("; "));
}

bool MainWindow::openPhaseModelFile(const QString& path) {
    std::vector<PhaseModel> phases;
    std::string error;
    std::vector<std::string> warnings;
    if (!Bridge::loadPhaseModel(path.toStdString(), phases, error, &warnings)) {
        QMessageBox::warning(this, tr("Модель фаз"), QString::fromStdString(error));
        return false;
    }
    // Если в модели нет коэффициента рассеяния, берём его из загруженной
    // базы эталонов (источник — запись базы; неизвестный источник не
    // выдумывается).
    const int adopted = bridge_->adoptRirFromDatabase(phases);
    bridge_->sample.active = phases;
    const QString note = describeWarnings(warnings);
    if (adopted > 0) {
        setStatus(tr("Коэффициент рассеяния взят из базы эталонов для фаз: %1%2")
                      .arg(adopted)
                      .arg(note.isEmpty() ? QString() : tr("; ") + note));
    } else if (!note.isEmpty()) {
        setStatus(note);
    }
    // Уточнение выполняется в фоне.
    onRefine();
    return true;
}

void MainWindow::onOpenPhaseModel() {
    const QString path = QFileDialog::getOpenFileName(
        this, tr("Открыть модель фаз"), QString(), tr("Модель фаз (*.json)"));
    if (path.isEmpty()) return;
    std::vector<PhaseModel> phases;
    std::string error;
    std::vector<std::string> warnings;
    if (!Bridge::loadPhaseModel(path.toStdString(), phases, error, &warnings)) {
        QMessageBox::warning(this, tr("Модель фаз"),
                             QString::fromStdString(error));
        return;
    }
    const int adopted = bridge_->adoptRirFromDatabase(phases);
    bridge_->sample.active = phases;
    const QString note = describeWarnings(warnings);
    if (adopted > 0) {
        setStatus(tr("Коэффициент рассеяния взят из базы эталонов для фаз: %1%2")
                      .arg(adopted)
                      .arg(note.isEmpty() ? QString() : tr("; ") + note));
    } else if (!note.isEmpty()) {
        setStatus(note);
    }
    // Уточнение выполняется в фоне.
    onRefine();
}

// --- Открытие структуры CIF -------------------------------------------------

void MainWindow::onOpenCif() {
    const QString path = QFileDialog::getOpenFileName(
        this, tr("Открыть структуру (CIF)"), QString(),
        xrdqt::Importer::dialogFilter(xrdqt::ImportKind::Reference));
    if (path.isEmpty()) return;
    openCif(path);
}

bool MainWindow::openCif(const QString& path) {
    // Структура читается и для сообщения пользователю, и для импорта в
    // библиотеку эталонов: библиотеку ведёт модуль импорта.
    PhaseModel model;
    std::string error;
    if (!Bridge::loadCifReference(path.toStdString(), model, error)) {
        QMessageBox::warning(this, tr("Не удалось открыть CIF"),
                             QString::fromStdString(error));
        return false;
    }
    const ImportSummary summary = importer_->importPaths({path.toStdString()}, false);
    bool accepted = false;
    for (const ImportResult& result : summary.results) {
        if (result.path == path.toStdString() && result.ok) accepted = true;
    }
    if (!accepted) {
        const QString message = summary.results.empty()
                                    ? tr("Файл не импортирован")
                                    : QString::fromStdString(summary.results.front().message);
        QMessageBox::warning(this, tr("Не удалось открыть CIF"), message);
        return false;
    }
    applyImportedReferences();
    setStatus(tr("Фаза из CIF: %1 — отражений: %2, I/Ic: %3")
                  .arg(QString::fromStdString(model.phase.name))
                  .arg(model.phase.hkl.size())
                  .arg(model.phase.has_rir
                           ? QString::number(model.phase.rir, 'f', 2)
                           : tr("не определён")));
    return true;
}

void MainWindow::onOpenDatabase() {
    const QString path = QFileDialog::getOpenFileName(
        this, tr("Открыть базу эталонов"), QString(), tr("База (*.csv)"));
    if (path.isEmpty()) return;
    std::vector<PhaseModel> phases;
    std::string error;
    if (!Bridge::loadReferenceDb(path.toStdString(), phases, error)) {
        QMessageBox::warning(this, tr("База эталонов"), QString::fromStdString(error));
        return;
    }
    // Источник коэффициента рассеяния: если в базе есть колонка rir_source —
    // он и есть источник; иначе указывается сама база (и её пометка).
    for (PhaseModel& model : phases) {
        if (!model.phase.has_rir || !model.phase.rir_source.empty()) continue;
        model.phase.rir_source = model.phase.source.empty()
                                     ? "reference_db"
                                     : ("reference_db:" + model.phase.source);
    }
    // База эталонов заменяет пул кандидатов; эталоны (CIF), принятые
    // импортёром, в неё не входят.
    reference_pool_ = phases;
    applyReferencePool();
    setStatus(tr("База эталонов: %1 фаз, отобрано кандидатов: %2")
                  .arg(phases.size())
                  .arg(bridge_->sample.preselected.size()));
}

// --- Сценарий ----------------------------------------------------------------

void MainWindow::onRefine() {
    if (!bridge_->sample.loaded) {
        setStatus(tr("Сначала откройте профиль."));
        return;
    }
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи."));
        return;
    }
    // Снимок состояния снимается в потоке окна: он привязывает ответ
    // фоновой задачи к этому образцу и к этой ревизии настроек.
    xrdqt::TaskRequest request;
    std::string error;
    if (!bridge_->prepareRefine(request, error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    task_request_ = request;
    // Уточнение считается в фоне: ядро работает с образцом целиком, а окно
    // остаётся живым (прогресс, отмена).
    startTask(TaskKind::Refine, tr("Уточнение"),
              [this, request](xrdqt::ProgressSink& sink) {
                  sink.report(5, "Подготовка данных образца");
                  if (sink.cancelled()) return;
                  task_computation_ = bridge_->computeRefinement(request);
                  if (!task_computation_.ok()) {
                      sink.fail(task_computation_.error);
                      return;
                  }
                  sink.report(100, "Уточнение завершено");
              });
}

void MainWindow::onFitWholeCurve() {
    if (!bridge_->sample.loaded) {
        setStatus(tr("Сначала откройте профиль."));
        return;
    }
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи."));
        return;
    }
    // Снимок состояния снимается в потоке окна: расчёт идёт по нему, а не по
    // изменяемому образцу.
    xrdqt::TaskRequest request;
    std::string error;
    if (!bridge_->prepareCurve(request, error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    task_request_ = request;
    // Совместная подгонка считается в фоне: ядро уточняет ВСЕ компоненты
    // одновременно по всей кривой, окно остаётся живым (прогресс, отмена).
    startTask(TaskKind::Curve, tr("Совместная подгонка по всей кривой"),
              [this, request](xrdqt::ProgressSink& sink) {
                  sink.report(5, "Подготовка данных образца");
                  if (sink.cancelled()) return;
                  task_computation_ = bridge_->computeCurve(request);
                  if (!task_computation_.ok()) {
                      sink.fail(task_computation_.error);
                      return;
                  }
                  sink.report(100, "Совместная подгонка завершена");
              });
}

void MainWindow::onGroupSelected(int index) {
    // Выделенная группа показывается на графике: её компоненты и точки
    // исходного измерения. Это только показ — расчёт не меняется.
    plot_->setSelectedGroup(index);
    if (index >= 0) {
        setStatus(groups_panel_->selectedSummary());
    }
}

void MainWindow::onGroupDetails(int index) {
    showGroupDetails(index);
}

void MainWindow::showRefinementResult() {
    refreshAll();
    QString quant_text;
    if (bridge_->sample.has_quantification) {
        QString lines;
        for (const xrd::PhaseQuantity& quantity : bridge_->sample.quantification.phases) {
            if (!lines.isEmpty()) lines += "\n";
            if (quantity.has_w) {
                lines += tr("%1: %2 % (S = %3, I/Ic = %4%5)")
                             .arg(QString::fromStdString(quantity.phase_id))
                             .arg(QString::number(quantity.w_percent, 'f', 2))
                             .arg(QString::number(quantity.scale, 'g', 6))
                             .arg(quantity.has_rir
                                      ? QString::number(quantity.rir, 'f', 2)
                                      : tr("—"))
                             .arg(quantity.rir_source.empty()
                                      ? QString()
                                      : tr(", источник: %1")
                                            .arg(QString::fromStdString(quantity.rir_source)));
            } else {
                lines += tr("%1: доля недоступна — %2")
                             .arg(QString::fromStdString(quantity.phase_id))
                             .arg(QString::fromStdString(quantity.reason));
            }
        }
        quant_text = tr("\n\nМассовые доли (Хилл–Хоуард, %1; база нормировки: %2):\n%3")
                         .arg(QString::fromStdString(bridge_->sample.quantification.mode))
                         .arg(QString::fromStdString(bridge_->sample.quantification.rir_basis))
                         .arg(lines);
    }
    showProperties(tr("Уточнение"),
                   QString::fromStdString(metricsText(bridge_->sample.refinement.metrics,
                                                      bridge_->sample.refinement.optimizer))
                       + quant_text);
    QString status = tr("Уточнение завершено: Rp = %1, Rwp = %2")
                         .arg(bridge_->sample.refinement.metrics.Rp, 0, 'f', 5)
                         .arg(bridge_->sample.refinement.metrics.Rwp, 0, 'f', 5);
    if (bridge_->sample.has_quantification
        && !bridge_->sample.quantification.phases.empty()) {
        const xrd::PhaseQuantity& first = bridge_->sample.quantification.phases.front();
        if (first.has_w) {
            status += tr("; массовая доля %1: %2 %")
                          .arg(QString::fromStdString(first.phase_id))
                          .arg(QString::number(first.w_percent, 'f', 2));
        }
    }
    setStatus(status);
}

void MainWindow::onEvaluateCandidates() {
    if (!bridge_->sample.loaded) {
        setStatus(tr("Сначала откройте профиль."));
        return;
    }
    if (bridge_->sample.candidates_pool.empty()) {
        setStatus(tr("Откройте базу эталонов — список кандидатов будет отобран "
                     "по совпадению линий с пиками."));
        return;
    }
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи."));
        return;
    }
    // Снимок состояния снимается до запуска фоновой задачи: ответ
    // применяется только к этому образцу и этой ревизии настроек.
    xrdqt::TaskRequest request;
    std::string error;
    if (!bridge_->prepareRank(request, xrdqt::Bridge::RankScope::Preselected,
                              std::string(), error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    task_request_ = request;
    // Пробная подгонка кандидатов считается в фоне.
    startTask(TaskKind::Rank, tr("Оценка кандидатов"),
              [this, request](xrdqt::ProgressSink& sink) {
                  sink.report(10, "Оценка кандидатов: пробная подгонка");
                  if (sink.cancelled()) return;
                  task_session_ = bridge_->computeRanking(request);
                  sink.report(100, "Оценка завершена");
              });
}

void MainWindow::onEvaluateAllCandidates() {
    if (!bridge_->sample.loaded) {
        setStatus(tr("Сначала откройте профиль."));
        return;
    }
    if (bridge_->sample.candidates_pool.empty()) {
        setStatus(tr("Откройте базу эталонов — список кандидатов будет отобран "
                     "по совпадению линий с пиками."));
        return;
    }
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи."));
        return;
    }
    xrdqt::TaskRequest request;
    std::string error;
    if (!bridge_->prepareRank(request, xrdqt::Bridge::RankScope::All, std::string(),
                              error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    task_request_ = request;
    startTask(TaskKind::RankAll, tr("Оценка всех кандидатов"),
              [this, request](xrdqt::ProgressSink& sink) {
                  sink.report(10, "Оценка всех кандидатов: пробная подгонка");
                  if (sink.cancelled()) return;
                  task_session_ = bridge_->computeRanking(request);
                  sink.report(100, "Оценка завершена");
              });
}

void MainWindow::onAddActivePhase() {
    QTreeWidgetItem* item = candidate_tree_->currentItem();
    if (item == nullptr) {
        setStatus(tr("Выберите кандидата в списке."));
        return;
    }
    onAddPhaseToRefinement(item->text(0));
}

void MainWindow::onAddPhaseToRefinement(const QString& phase_id) {
    if (phase_id.isEmpty()) {
        setStatus(tr("Выберите кандидата в списке."));
        return;
    }
    if (!bridge_->sample.loaded) {
        setStatus(tr("Сначала откройте профиль."));
        return;
    }
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи."));
        return;
    }
    const std::string id = phase_id.toStdString();
    // Фоновая задача привязывается к образцу и ревизии настроек: результат,
    // посчитанный для изменившегося состояния, не применяется.
    const std::string sample_id = bridge_->sample.sample_id;
    const unsigned long long revision = bridge_->sample.settings_revision;
    task_phase_id_ = phase_id;
    startTask(TaskKind::RefinePhase, tr("Уточнение с новой фазой"),
              [this, id, sample_id, revision](xrdqt::ProgressSink& sink) {
                  std::string error;
                  sink.report(5, "Проверка состояния образца");
                  if (sink.cancelled()) return;
                  if (!bridge_->isCurrent(sample_id, revision)) {
                      sink.fail("состояние образца изменилось — результат не применён");
                      return;
                  }
                  sink.report(20, "Совместное уточнение активного набора");
                  if (sink.cancelled()) return;
                  // Активный набор уточняется вместе с новой фазой, а
                  // оставшиеся кандидаты оцениваются заново — с новым Rwp до,
                  // новым улучшением и новыми совпадениями.
                  if (!bridge_->addPhaseAndRerank(id, error)) {
                      sink.fail(error);
                      return;
                  }
                  sink.report(100, "Уточнение и переоценка кандидатов завершены");
              });
}

void MainWindow::onRemovePhase(const QString& phase_id) {
    if (phase_id.isEmpty()) {
        setStatus(tr("Выберите активную фазу в списке."));
        return;
    }
    if (!bridge_->sample.loaded) {
        setStatus(tr("Сначала откройте профиль."));
        return;
    }
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи."));
        return;
    }
    const std::string id = phase_id.toStdString();
    const std::string sample_id = bridge_->sample.sample_id;
    const unsigned long long revision = bridge_->sample.settings_revision;
    task_phase_id_ = phase_id;
    startTask(TaskKind::RefinePhase, tr("Снятие фазы и переоценка кандидатов"),
              [this, id, sample_id, revision](xrdqt::ProgressSink& sink) {
                  std::string error;
                  sink.report(5, "Проверка состояния образца");
                  if (sink.cancelled()) return;
                  if (!bridge_->isCurrent(sample_id, revision)) {
                      sink.fail("состояние образца изменилось — результат не применён");
                      return;
                  }
                  sink.report(20, "Снятие фазы и совместное уточнение");
                  if (sink.cancelled()) return;
                  // Фаза снимается из активного набора, остальные фазы
                  // уточняются совместно, а кандидаты оцениваются заново:
                  // список пересчитывается под новый набор.
                  if (!bridge_->removePhase(id, error)) {
                      sink.fail(error);
                      return;
                  }
                  sink.report(100, "Фаза снята, кандидаты переоценены");
              });
}

void MainWindow::onExportReport() {
    if (!bridge_->sample.loaded) {
        setStatus(tr("Нечего экспортировать."));
        return;
    }
    const QString path = QFileDialog::getSaveFileName(
        this, tr("Экспорт отчёта"), QString(), tr("Отчёт (*.json)"));
    if (path.isEmpty()) return;
    const QString csv_path = path.endsWith(".json", Qt::CaseInsensitive)
                                 ? path.left(path.size() - 5) + "_report.csv"
                                 : path + "_report.csv";
    std::string error;
    if (!exportReport(bridge_->sample, path.toStdString(), csv_path.toStdString(),
                      error)) {
        QMessageBox::warning(this, tr("Экспорт отчёта"),
                             QString::fromStdString(error));
        return;
    }
    setStatus(tr("Отчёт записан: %1 и %2").arg(path).arg(csv_path));
}

void MainWindow::onSaveProject() {
    if (!bridge_->sample.loaded) {
        setStatus(tr("Нечего сохранять."));
        return;
    }
    const QString path = QFileDialog::getSaveFileName(
        this, tr("Сохранить проект"), QString(), tr("Проект (*.json)"));
    if (path.isEmpty()) return;
    saveProjectTo(path);
}

bool MainWindow::saveProjectTo(const QString& path) {
    if (!bridge_->sample.loaded) {
        setStatus(tr("Нечего сохранять."));
        return false;
    }
    std::string error;
    if (!bridge_->saveProject(path.toStdString(), error)) {
        QMessageBox::warning(this, tr("Сохранение проекта"),
                             QString::fromStdString(error));
        return false;
    }
    last_project_ = path;
    setStatus(tr("Проект сохранён: %1").arg(path));
    return true;
}

void MainWindow::onLoadProject() {
    const QString path = QFileDialog::getOpenFileName(
        this, tr("Загрузить проект"), QString(), tr("Проект (*.json)"));
    if (path.isEmpty()) return;
    loadProjectFrom(path);
}

bool MainWindow::loadProjectFrom(const QString& path) {
    // Пока идёт фоновая задача, проект не грузится: иначе её ответ
    // пришлось бы применять к уже сменённому образцу.
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи."));
        return false;
    }
    std::string error;
    if (!bridge_->loadProject(path.toStdString(), error)) {
        QMessageBox::warning(this, tr("Загрузка проекта"),
                             QString::fromStdString(error));
        return false;
    }
    last_project_ = path;
    // Пул кандидатов проекта становится источником кандидатов окна.
    reference_pool_ = bridge_->sample.candidates_pool;
    // Настройки из проекта переносятся в окно.
    const int mode_index = bridge_->sample.radiation.mode == xrd::RadiationMode::FromHeader ? 0
                           : bridge_->sample.radiation.mode == xrd::RadiationMode::CuKa1     ? 1
                           : bridge_->sample.radiation.mode == xrd::RadiationMode::CuDoublet ? 2
                                                                                             : 3;
    {
        // Настройки из проекта переносятся в окно без лишних пересчётов:
        // сигналы блокируются, пересчёт выполняется ниже явно.
        const QSignalBlocker blocker_mode(radiation_mode_);
        const QSignalBlocker blocker_l1(lambda1_);
        const QSignalBlocker blocker_l2(lambda2_);
        const QSignalBlocker blocker_ratio(ratio_);
        const QSignalBlocker blocker_method(background_method_);
        const QSignalBlocker blocker_degree(background_degree_);
        const QSignalBlocker blocker_interp(interpolation_);
        const QSignalBlocker blocker_boundary(boundary_);
        const QSignalBlocker blocker_subtract(subtract_background_);
        const QSignalBlocker blocker_weights(weights_scheme_);
        const QSignalBlocker blocker_refine_cell(refine_cell_);
        radiation_mode_->setCurrentIndex(mode_index);
        lambda1_->setValue(bridge_->sample.radiation.lambda1_A);
        lambda2_->setValue(bridge_->sample.radiation.lambda2_A);
        ratio_->setValue(bridge_->sample.radiation.ratio);
        background_method_->setCurrentText(
            QString::fromStdString(bridge_->sample.background_method));
        background_degree_->setValue(bridge_->sample.background_degree);
        interpolation_->setCurrentText(
            QString::fromStdString(bridge_->sample.interpolation));
        boundary_->setCurrentText(QString::fromStdString(bridge_->sample.boundary));
        subtract_background_->setChecked(bridge_->sample.subtract_background);
        weights_scheme_->setCurrentIndex(bridge_->sample.weights_scheme ==
                                                 "poisson_from_sigma"
                                             ? 1
                                             : 0);
        refine_cell_->setChecked(bridge_->sample.refine_cell);
    }
    updateRadiationHint();
    std::string recompute_error;
    // Пересчёт приводит обработку к восстановленным настройкам; если фон и
    // пики не изменились, единый результат расчёта остаётся актуальным —
    // иначе после открытия проекта график потерял бы расчётную кривую.
    bridge_->recomputeKeepingCurve(recompute_error);
    std::string refine_error;
    if (!bridge_->sample.active.empty()) {
        bridge_->refine(refine_error);
    }
    refreshAll();
    // Метка образца обновляется: без этого на экране остаётся
    // предыдущий образец, хотя загружен другой.
    syncUiWithSample();
    setStatus(tr("Проект загружен: %1").arg(path));
    return true;
}

// --- Правки -------------------------------------------------------------------

void MainWindow::onAnchorsChanged() {
    bridge_->sample.background_manual = !bridge_->sample.anchors.empty();
    bridge_->markStale("изменены опорные точки фона");
    std::string error;
    // Фон пересчитывается от исходных интенсивностей, а не от уже
    // скорректированного сигнала.
    if (!bridge_->recompute(error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    plot_->refresh(*bridge_);
    refreshPeakList();
    setStatus(tr("Опорных точек фона: %1; фон пересчитан от исходного сигнала")
                  .arg(bridge_->sample.anchors.size()));
}

void MainWindow::onPeaksChanged() {
    bridge_->markStale("изменён список пиков");
    plot_->refresh(*bridge_);
    refreshPeakList();
    setStatus(tr("Пиков: %1 (ручных %2)")
                  .arg(bridge_->sample.peaks.size())
                  .arg(bridge_->sample.manual_peaks.size()));
}

void MainWindow::onPeakSelected(int index, double two_theta_deg) {
    selected_peak_ = index;
    selected_two_theta_ = two_theta_deg;
    const std::vector<xrd::Peak> peaks = bridge_->effectivePeaks();
    if (index >= 0 && index < static_cast<int>(peaks.size())) {
        updating_fwhm_ = true;
        fwhm_->setValue(peaks[static_cast<std::size_t>(index)].fwhm_deg);
        updating_fwhm_ = false;
        peak_list_->setCurrentRow(index);
    }
    showProperties(tr("Пик"),
                   tr("2θ = %1°\nFWHM = %2° 2θ")
                       .arg(two_theta_deg, 0, 'f', 4)
                       .arg(fwhm_->value(), 0, 'f', 4));
}

void MainWindow::onPeakListRowChanged(int row) {
    if (row < 0) return;
    const std::vector<xrd::Peak> peaks = bridge_->effectivePeaks();
    if (row >= static_cast<int>(peaks.size())) return;
    onPeakSelected(row, peaks[static_cast<std::size_t>(row)].two_theta_deg);
    plot_->selectPeak(row);
}

void MainWindow::onFwhmChanged(double value) {
    if (updating_fwhm_) return;
    if (selected_peak_ < 0) {
        setStatus(tr("Сначала выберите пик в списке пиков."));
        return;
    }
    std::string error;
    if (!bridge_->setPeakFwhm(selected_peak_, value, error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    refreshPeakList();
    plot_->refresh(*bridge_);
    setStatus(tr("FWHM пика 2θ = %1°: %2° 2θ")
                  .arg(selected_two_theta_, 0, 'f', 4)
                  .arg(value, 0, 'f', 4));
}

void MainWindow::onRadiationChanged() {
    applyRadiation();
    updateRadiationHint();
    syncTheorySpectrum();
    if (!bridge_->sample.loaded) return;
    bridge_->markStale("изменено излучение");
    std::string error;
    // Фон от излучения не зависит, а пики — зависят от длины волны.
    bridge_->recompute(error);
    refreshPeakList();
    plot_->refresh(*bridge_);
    setStatus(tr("Излучение: %1")
                  .arg(QString::fromStdString(bridge_->sample.radiation.describe())));
}

void MainWindow::applyRadiation() {
    // Режимы интерфейса и модель ядра (xrd::RadiationSpec) — одно и то же:
    //   0 — λ из измерения (заголовок);
    //   1 — монохроматический Cu Kα1;
    //   2 — дублет Cu Kα1/Kα2;
    //   3 — пользовательские параметры (две λ и отношение Iα2/Iα1).
    switch (radiation_mode_->currentIndex()) {
        case 0:
            bridge_->sample.radiation.mode = xrd::RadiationMode::FromHeader;
            break;
        case 1:
            bridge_->sample.radiation.mode = xrd::RadiationMode::CuKa1;
            break;
        case 2:
            bridge_->sample.radiation.mode = xrd::RadiationMode::CuDoublet;
            break;
        default:
            bridge_->sample.radiation.mode = xrd::RadiationMode::Custom;
            break;
    }
    bridge_->sample.radiation.lambda1_A = lambda1_->value();
    bridge_->sample.radiation.lambda2_A = lambda2_->value();
    bridge_->sample.radiation.ratio = ratio_->value();
    bridge_->sample.radiation.doublet_absolute = doublet_absolute_->isChecked();
    bridge_->updateSpectrum();
    updateRadiationControls();
}

void MainWindow::syncTheorySpectrum() {
    // Теория считается по тому же спектру, что и поиск фаз и уточнение:
    // одного источника излучения на весь расчёт.
    theory_panel_->setSpectrum(bridge_->sample.spectrum,
                                bridge_->sample.radiation.describe());
}

void MainWindow::updateRadiationControls() {
    // Поля, которые задаёт пользователь, включаются только там, где они
    // имеют смысл; в остальных режимах показываются вычисленные значения.
    const int mode = radiation_mode_->currentIndex();
    const bool custom = (mode == 3);
    const bool doublet = (mode == 2);
    lambda1_->setEnabled(custom);
    lambda2_->setEnabled(custom);
    ratio_->setEnabled(doublet || custom);
    doublet_absolute_->setEnabled(doublet);
    const std::vector<xrd::SpectrumComponent> components =
        bridge_->sample.radiation.components();
    {
        // Значения показываются из модели ядра: в режиме дублета это и есть
        // обе линии, выведенные из эффективной λ заголовка.
        const QSignalBlocker blocker1(lambda1_);
        const QSignalBlocker blocker2(lambda2_);
        if (!components.empty()) lambda1_->setValue(components[0].wavelength_A);
        if (components.size() > 1) lambda2_->setValue(components[1].wavelength_A);
    }
}

void MainWindow::updateRadiationHint() {
    radiation_hint_->setText(
        QString::fromStdString(bridge_->sample.radiation.describe()));
    radiation_hint_->setToolTip(
        tr("Единый спектр используется и для теоретического расчёта, "
           "и для пробной оценки кандидатов, и для итогового уточнения."));
    // Предупреждение об эффективной длине волны из заголовка.
    const std::string caveat = bridge_->sample.radiation.caveat();
    radiation_caveat_->setText(QString::fromStdString(caveat));
    radiation_caveat_->setVisible(!caveat.empty());
    const std::string unknown = bridge_->sample.radiation.unknownReason();
    if (!unknown.empty()) {
        radiation_caveat_->setVisible(true);
        radiation_caveat_->setText(QString::fromStdString(unknown));
    }
}

void MainWindow::onBackgroundChanged() {
    if (!bridge_->sample.loaded) return;
    const QString method = background_method_->currentText();
    bridge_->sample.background_manual = (method == QLatin1String("manual"));
    bridge_->sample.background_method = method.toStdString();
    bridge_->sample.background_degree = background_degree_->value();
    bridge_->sample.interpolation = interpolation_->currentText().toStdString();
    bridge_->sample.boundary = boundary_->currentText().toStdString();
    bridge_->markStale("изменены настройки фона");
    std::string error;
    if (!bridge_->recompute(error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    refreshPeakList();
    plot_->refresh(*bridge_);
    setStatus(tr("Фон пересчитан от исходного сигнала: метод %1, степень %2")
                  .arg(method)
                  .arg(background_degree_->value()));
}

void MainWindow::onComputeBackground() {
    if (!bridge_->sample.loaded) {
        setStatus(tr("Сначала откройте профиль."));
        return;
    }
    bridge_->markStale("пересчитан фон");
    std::string error;
    if (!bridge_->recompute(error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    refreshPeakList();
    plot_->refresh(*bridge_);
    setStatus(tr("Фон определён от исходных интенсивностей; прежние результаты "
                 "подгонки помечены устаревшими."));
}

void MainWindow::onSubtractBackgroundChanged(bool checked) {
    bridge_->sample.subtract_background = checked;
    bridge_->markStale(checked ? "фон вычтен из сигнала"
                                : "фон возвращён в сигнал");
    std::string error;
    // Фон не пересчитывается от скорректированного сигнала: меняется только
    // рабочий сигнал, сам фон остаётся прежним.
    if (!bridge_->computeBackground(error)) {
        setStatus(QString::fromStdString(error));
        return;
    }
    bridge_->detectPeaks(error);
    refreshPeakList();
    plot_->refresh(*bridge_);
    setStatus(checked ? tr("Фон вычтен: рабочий сигнал — исходный минус фон.")
                      : tr("Фон возвращён в сигнал: рабочий сигнал — исходный."));
}

void MainWindow::onWeightsChanged() {
    bridge_->sample.weights_scheme = (weights_scheme_->currentIndex() == 1)
                                         ? "poisson_from_sigma"
                                         : "unit";
    bridge_->markStale("изменена схема весов");
    updateStaleHint();
    setStatus(tr("Схема весов: %1; настройка применена к пробной подгонке "
                 "и к уточнению одинаково")
                  .arg(weights_scheme_->currentText()));
}

void MainWindow::onRefineCellChanged(bool checked) {
    bridge_->sample.refine_cell = checked;
    bridge_->markStale(checked ? "включено уточнение решётки фаз"
                                : "выключено уточнение решётки фаз");
    updateStaleHint();
    setStatus(checked
                  ? tr("Уточнение решётки включено: уточняются независимые "
                       "параметры решётки активных фаз, начальные значения — "
                       "из файла CIF или ручного ввода. Нажмите «Уточнить».")
                  : tr("Уточнение решётки выключено: ячейки фаз остаются "
                       "фиксированными (значения из файла CIF или ручного ввода). "
                       "Нажмите «Уточнить»."));
}

void MainWindow::onMaskChanged() {
    bridge_->setMaskRange(mask_enabled_->isChecked(), mask_from_->value(),
                          mask_to_->value());
    bridge_->markStale("изменена маска точек");
    std::string error;
    bridge_->recompute(error);
    refreshPeakList();
    plot_->refresh(*bridge_);
    updateStaleHint();
    setStatus(tr("Маска 2θ: %1–%2°; точки вне диапазона исключены из подгонки "
                 "и из поиска пиков")
                  .arg(mask_from_->value(), 0, 'f', 3)
                  .arg(mask_to_->value(), 0, 'f', 3));
}

void MainWindow::onToggleAnchors(bool checked) {
    plot_->setEditMode(checked ? EditMode::Anchors : EditMode::None);
    if (checked) edit_peaks_->setChecked(false);
    setStatus(checked ? tr("Левый щелчок — добавить опорную точку, "
                           "перетаскивание — сдвинуть, правая кнопка — удалить.")
                      : tr("Режим правки фона выключен."));
}

void MainWindow::onTogglePeaks(bool checked) {
    plot_->setEditMode(checked ? EditMode::Peaks : EditMode::None);
    if (checked) edit_anchors_->setChecked(false);
    setStatus(checked ? tr("Левый щелчок — добавить пик, перетаскивание — сдвинуть, "
                           "правая кнопка — удалить.")
                      : tr("Режим правки пиков выключен."));
}

void MainWindow::onResetAnchors() {
    bridge_->sample.anchors.clear();
    bridge_->sample.background_manual = false;
    bridge_->markStale("сброшены опорные точки фона");
    std::string error;
    bridge_->recompute(error);
    refreshPeakList();
    plot_->refresh(*bridge_);
}

void MainWindow::onResetManualPeaks() {
    bridge_->sample.manual_peaks.clear();
    bridge_->markStale("сброшены ручные пики");
    plot_->refresh(*bridge_);
    refreshPeakList();
}

void MainWindow::onCandidateActivated(QTreeWidgetItem* item, int column) {
    Q_UNUSED(column)
    if (item == nullptr) return;
    const std::string id = item->text(0).toStdString();
    // Кандидат, ещё не оцененный, оценивается отдельно — в фоне.
    bool evaluated = false;
    for (const xrd::CandidateEvaluation& evaluation : bridge_->sample.candidates) {
        if (evaluation.phase_id == id) evaluated = true;
    }
    if (!evaluated && !bridge_->sample.candidates_pool.empty()) {
        if (busy_ || runner_->busy()) {
            setStatus(tr("Дождитесь окончания фоновой задачи."));
            return;
        }
        task_phase_id_ = item->text(0);
        xrdqt::TaskRequest request;
        std::string error;
        if (!bridge_->prepareRank(request, xrdqt::Bridge::RankScope::OnePhase, id,
                                  error)) {
            setStatus(QString::fromStdString(error));
            return;
        }
        task_request_ = request;
        startTask(TaskKind::RankOne, tr("Оценка кандидата %1").arg(task_phase_id_),
                  [this, id, request](xrdqt::ProgressSink& sink) {
                      sink.report(10, "Пробная подгонка кандидата " +
                                           QString::fromStdString(id).toStdString());
                      if (sink.cancelled()) return;
                      task_session_ = bridge_->computeRanking(request);
                      sink.report(100, "Оценка завершена");
                  });
        return;
    }
    showProperties(tr("Кандидат"), candidateDetails(id));
}

void MainWindow::onPhaseActivated(QTreeWidgetItem* item, int column) {
    Q_UNUSED(column)
    if (item == nullptr) return;
    // Свойства активной фазы: ячейка, объём, определимость, вклад, доля.
    showProperties(tr("Активная фаза"), phaseDetails(item->text(0).toStdString()));
}

void MainWindow::refreshAll() {
    plot_->refresh(*bridge_);
    refreshPhaseList();
    refreshCandidateList();
    refreshPeakList();
    groups_panel_->setGroups(bridge_->sample.groups);
    updateStaleHint();
}

void MainWindow::refreshPhaseList() {
    // Свойства активных фаз считает ядро (тот же расчёт, что и в отчёте):
    // ячейка, объём, численная определимость, вклад в профиль и доля.
    bridge_->sample.properties = bridge_->phaseProperties();
    phases_panel_->setPhases(bridge_->sample.properties);
    // Кандидаты, которые можно добавить в уточнение следующим шагом.
    std::vector<std::string> candidates;
    for (const PhaseModel& model : bridge_->sample.candidates_pool) {
        bool active = false;
        for (const PhaseModel& item : bridge_->sample.active) {
            if (item.phase.phase_id == model.phase.phase_id) active = true;
        }
        if (!active) candidates.push_back(model.phase.phase_id);
    }
    phases_panel_->setCandidates(candidates);
}

void MainWindow::refreshCandidateList() {
    candidate_tree_->clear();
    // Счётчики карточки кандидата — РАЗНЫЕ по смыслу, поэтому и в столбцах
    // они разные: ожидаемые линии эталона, совпавшие с пиками линии эталона,
    // сильные линии эталона без пика и необъяснённые пики образца.
    for (std::size_t i = 0; i < bridge_->sample.candidates.size(); ++i) {
        const xrd::CandidateEvaluation& evaluation = bridge_->sample.candidates[i];
        QTreeWidgetItem* item = new QTreeWidgetItem(candidate_tree_);
        item->setText(0, QString::fromStdString(evaluation.phase_id));
        item->setText(1, number(evaluation.delta_rwp_percent_points, 2));
        item->setText(2, decisionLabel(QString::fromStdString(evaluation.decision)));
        item->setText(3, evaluation.n_expected_lines > 0
                              ? tr("%1 (сильных %2)")
                                    .arg(evaluation.n_expected_lines)
                                    .arg(evaluation.n_expected_strong_lines)
                              : tr("—"));
        item->setText(4, QString::number(evaluation.n_matched));
        item->setText(5, QString::number(evaluation.n_unmatched_ref));
        item->setText(6, QString::number(evaluation.n_unmatched_obs));
        item->setText(7, evaluation.source.empty()
                              ? tr("—")
                              : QString::fromStdString(evaluation.source));
        item->setToolTip(0, QString::fromStdString(evaluation.decision_reason));
        item->setToolTip(1, tr("Rwp до: %1, после: %2")
                              .arg(number(evaluation.rwp_before, 5))
                              .arg(number(evaluation.rwp_after, 5)));
        item->setToolTip(3, tr("Ожидаемые линии эталона в измеренном диапазоне: %1, "
                               "из них сильных (выше порога): %2")
                              .arg(evaluation.n_expected_lines)
                              .arg(evaluation.n_expected_strong_lines));
        item->setToolTip(4, tr("Совпавших теоретических отражений: %1, "
                               "разных пиков образца: %2, независимых свидетельств "
                               "(разных новых пиков): %3")
                              .arg(evaluation.n_matched_reflections)
                              .arg(evaluation.n_matched_peaks)
                              .arg(evaluation.n_newly_explained));
        item->setToolTip(5, tr("Сильные линии эталона, для которых нет пика: %1")
                              .arg(evaluation.n_unmatched_ref));
        item->setToolTip(6, tr("Пики образца, не объяснённые ни активными фазами, "
                               "ни кандидатом: %1")
                              .arg(evaluation.n_unmatched_obs));
        if (!evaluation.ambiguous_with.empty()) {
            item->setToolTip(2, tr("Неразличим с кандидатом %1: улучшения почти "
                                   "одинаковы, данные не позволяют выбрать один "
                                   "из них.")
                                 .arg(QString::fromStdString(evaluation.ambiguous_with)));
        }
        // Раскрываемый список линий: положение и отклонение.
        if (!evaluation.matched_ref.empty()) {
            QTreeWidgetItem* matched = new QTreeWidgetItem(item);
            matched->setText(0, tr("Совпавшие линии эталона (%1)")
                                 .arg(evaluation.matched_ref.size()));
            matched->setText(1, tr("2θ, отклонение"));
            for (const xrd::MatchedRef& line : evaluation.matched_ref) {
                QTreeWidgetItem* entry = new QTreeWidgetItem(matched);
                entry->setText(0, tr("(%1 %2 %3)")
                                   .arg(line.hkl.h)
                                   .arg(line.hkl.k)
                                   .arg(line.hkl.l));
                entry->setText(1, tr("%1° / %2°")
                                   .arg(number(line.two_theta_deg, 3))
                                   .arg(number(line.observed_two_theta_deg, 3)));
                entry->setText(2, tr("отклонение %1°")
                                   .arg(number(line.deviation_deg, 4)));
                entry->setText(3, tr("I, %")
                                   .arg(number(line.intensity, 1)));
            }
        }
        if (i < bridge_->sample.unmatched_ref.size() &&
            !bridge_->sample.unmatched_ref[i].empty()) {
            const std::vector<xrd::UnmatchedRef>& refs = bridge_->sample.unmatched_ref[i];
            QTreeWidgetItem* unmatched = new QTreeWidgetItem(item);
            unmatched->setText(0, tr("Сильные линии эталона без пика (%1)")
                                    .arg(refs.size()));
            for (const xrd::UnmatchedRef& ref : refs) {
                QTreeWidgetItem* entry = new QTreeWidgetItem(unmatched);
                entry->setText(0, tr("(%1 %2 %3)")
                                   .arg(ref.hkl.h)
                                   .arg(ref.hkl.k)
                                   .arg(ref.hkl.l));
                entry->setText(1, tr("%1°").arg(number(ref.two_theta_deg, 3)));
                entry->setText(2, ref.deviation_deg >= 0.0
                                       ? tr("до ближайшего пика %1°")
                                             .arg(number(ref.deviation_deg, 4))
                                       : tr("рядом пиков нет"));
            }
        }
        if (i < bridge_->sample.unmatched_obs.size() &&
            !bridge_->sample.unmatched_obs[i].empty()) {
            const std::vector<xrd::UnmatchedObs>& obs = bridge_->sample.unmatched_obs[i];
            QTreeWidgetItem* unexplained = new QTreeWidgetItem(item);
            unexplained->setText(0, tr("Необъяснённые пики образца (%1)")
                                       .arg(obs.size()));
            for (const xrd::UnmatchedObs& peak : obs) {
                QTreeWidgetItem* entry = new QTreeWidgetItem(unexplained);
                entry->setText(1, tr("%1°").arg(number(peak.two_theta_deg, 3)));
                entry->setText(3, tr("I, %1").arg(number(peak.intensity, 0)));
            }
        }
    }
    // Не оценённые кандидаты пула показываем ниже — с пометкой и причиной.
    for (std::size_t i = 0; i < bridge_->sample.candidates_pool.size(); ++i) {
        const PhaseModel& model = bridge_->sample.candidates_pool[i];
        bool evaluated = false;
        for (const xrd::CandidateEvaluation& evaluation : bridge_->sample.candidates) {
            if (evaluation.phase_id == model.phase.phase_id) evaluated = true;
        }
        if (evaluated) continue;
        QTreeWidgetItem* item = new QTreeWidgetItem(candidate_tree_);
        item->setText(0, QString::fromStdString(model.phase.phase_id));
        item->setText(1, tr("не оценён"));
        item->setText(2, tr("кандидат"));
        item->setText(7, model.phase.source.empty()
                              ? tr("—")
                              : QString::fromStdString(model.phase.source));
        item->setToolTip(0, tr("Оценка не выполнялась: двойной щелчок — оценить "
                               "этого кандидата по пробной подгонке."));
        item->setToolTip(3, tr("Данных нет: кандидат не оценивался, поэтому "
                               "ожидаемые линии не подсчитаны."));
    }
}

void MainWindow::refreshPeakList() {
    const bool blocked = peak_list_->blockSignals(true);
    peak_list_->clear();
    const std::vector<xrd::Peak> peaks = bridge_->effectivePeaks();
    for (std::size_t i = 0; i < peaks.size(); ++i) {
        const xrd::Peak& peak = peaks[i];
        const QString text = tr("2θ = %1° · I = %2 · FWHM = %3°")
                                 .arg(number(peak.two_theta_deg, 3))
                                 .arg(number(peak.intensity, 0))
                                 .arg(number(peak.fwhm_deg, 3));
        peak_list_->addItem(text);
    }
    if (selected_peak_ >= 0 && selected_peak_ < static_cast<int>(peaks.size())) {
        peak_list_->setCurrentRow(selected_peak_);
    }
    peak_list_->blockSignals(blocked);
}

void MainWindow::updateStaleHint() {
    QStringList parts;
    if (bridge_->sample.computation_stale) parts << tr("расчёт устарел");
    if (bridge_->sample.refinement_stale) parts << tr("уточнение устарело");
    if (bridge_->sample.candidates_stale) parts << tr("оценка кандидатов устарела");
    if (parts.isEmpty()) {
        stale_label_->setText(QString());
        return;
    }
    stale_label_->setText(parts.join(QStringLiteral("; ")) + tr(" — пересчитайте"));
    QStringList reasons;
    for (const std::string& reason : bridge_->sample.stale_reasons) {
        reasons << QString::fromStdString(reason);
    }
    stale_label_->setToolTip(reasons.join(QStringLiteral("; ")));
}

void MainWindow::showProperties(const QString& title, const QString& text) {
    properties_->setPlainText(title + QLatin1String("\n\n") + text);
}

void MainWindow::setStatus(const QString& text) {
    statusBar()->showMessage(text);
}

// --- Подробности ---------------------------------------------------------------

QString MainWindow::candidateDetails(const std::string& phase_id) const {
    for (std::size_t i = 0; i < bridge_->sample.candidates.size(); ++i) {
        const xrd::CandidateEvaluation& evaluation = bridge_->sample.candidates[i];
        if (evaluation.phase_id != phase_id) continue;
        const PhaseDiagnostics* diag =
            (i < bridge_->sample.diagnostics.size())
                ? &bridge_->sample.diagnostics[i]
                : nullptr;
        QString text = tr("Фаза: %1\nРешение: %2\nRwp до: %3, после: %4\n"
                          "Улучшение: %5 п.п.\nСовпавших теоретических отражений: %6, "
                          "разных пиков образца: %7\n"
                          "Независимых свидетельств (разных новых пиков): %8\n"
                          "Ожидаемые линии эталона в диапазоне: %9 (сильных %10)\n"
                          "Сильных линий эталона без пика: %11; "
                          "необъяснённых пиков образца: %12\nИсточник структуры: %13")
                          .arg(QString::fromStdString(evaluation.phase_id))
                          .arg(decisionLabel(QString::fromStdString(evaluation.decision)))
                          .arg(number(evaluation.rwp_before, 5))
                          .arg(number(evaluation.rwp_after, 5))
                          .arg(number(evaluation.delta_rwp_percent_points, 2))
                          .arg(evaluation.n_matched_reflections)
                          .arg(evaluation.n_matched_peaks)
                          .arg(evaluation.n_newly_explained)
                          .arg(evaluation.n_expected_lines)
                          .arg(evaluation.n_expected_strong_lines)
                          .arg(evaluation.n_unmatched_ref)
                          .arg(evaluation.n_unmatched_obs)
                          .arg(evaluation.source.empty()
                                   ? tr("не указан")
                                   : QString::fromStdString(evaluation.source));
        if (!evaluation.ambiguous_with.empty()) {
            text += tr("\nНеразличим с кандидатом %1: улучшения отличаются "
                       "меньше порога неразличимости — выбор не определяется "
                       "данными.")
                        .arg(QString::fromStdString(evaluation.ambiguous_with));
        }
        if (diag != nullptr) {
            if (!diag->matched_lines.empty()) {
                QStringList labels;
                for (const std::string& label : diag->matched_lines) {
                    labels << QString::fromStdString(label);
                }
                text += tr("\nДиагностические линии: %1")
                            .arg(labels.join(QStringLiteral(", ")));
            }
            if (!diag->unmatched_obs_two_theta.empty()) {
                text += tr("\nНеобъяснённые пики (%1): %2°")
                            .arg(diag->n_unmatched_obs)
                            .arg(numberList(diag->unmatched_obs_two_theta, 3));
            }
            if (!diag->unmatched_ref_two_theta.empty()) {
                text += tr("\nСильные эталонные линии без пика (%1): %2°")
                            .arg(diag->n_unmatched_ref)
                            .arg(numberList(diag->unmatched_ref_two_theta, 3));
            }
            if (diag->quantifiable >= 0.0) {
                text += tr("\nЧисловая определимость: подтверждено %1 сильных линий "
                           "из %2")
                            .arg(diag->n_matched)
                            .arg(QString::number(diag->quantifiable * 100.0, 'f', 0) +
                                 QStringLiteral(" %"));
            }
        }
        text += tr("\n\nПричина решения: %1")
                    .arg(QString::fromStdString(evaluation.decision_reason));
        return text;
    }
    return tr("Кандидат %1 не оценён.").arg(QString::fromStdString(phase_id));
}

QString MainWindow::groupDetails(int index) const {
    const std::vector<ObservedGroupView>& groups = bridge_->sample.groups;
    if (index < 0 || index >= static_cast<int>(groups.size())) {
        return tr("Группа не выбрана.");
    }
    const ObservedGroupView& group = groups[static_cast<std::size_t>(index)];
    QString text = tr("Наблюдаемая группа %1\n"
                      "Наблюдаемый максимум: 2θ = %2°, I = %3 counts, "
                      "FWHM = %4°\n"
                      "Точек в группе: %5 (с %6 по %7)\n"
                      "Принятая модель: %8\n"
                      "Компонент: %9\n"
                      "Суммарная площадь: %10 (неопределённость %11)\n\n"
                      "Причина решения: %12")
                        .arg(static_cast<int>(group.index) + 1)
                        .arg(number(group.two_theta_deg, 3))
                        .arg(number(group.intensity, 0))
                        .arg(number(group.fwhm_deg, 3))
                        .arg(static_cast<int>(group.points.size()))
                        .arg(static_cast<int>(group.first_point))
                        .arg(static_cast<int>(group.last_point))
                        .arg(QString::fromStdString(groupModelLabel(group.chosen_model)))
                        .arg(static_cast<int>(group.components.size()))
                        .arg(number(group.total_area, 1))
                        .arg(number(group.total_area_uncertainty, 1))
                        .arg(QString::fromStdString(group.decision_reason));
    if (!group.alternative_model.empty()) {
        text += tr("\nРассмотренная альтернатива: %1")
                    .arg(QString::fromStdString(groupModelLabel(group.alternative_model)));
    }
    if (group.ambiguous) {
        text += tr("\n\nИндивидуальные параметры неоднозначны.\nПричина: %1")
                    .arg(QString::fromStdString(
                        group.ambiguity_reason.empty()
                            ? std::string("причина не указана")
                            : group.ambiguity_reason));
    }
    text += tr("\n\nКомпоненты модели:");
    for (const GroupComponentView& component : group.components) {
        text += tr("\n  %1: 2θ = %2°, высота = %3, FWHM = %4°, площадь = %5; "
                   "источник параметров: %6; признак: %7")
                    .arg(QString::fromStdString(component.id))
                    .arg(number(component.two_theta_deg, 3))
                    .arg(number(component.height, 1))
                    .arg(number(component.fwhm_deg, 3))
                    .arg(number(component.area, 1))
                    .arg(QString::fromStdString(
                        component.parameter_source.empty()
                            ? std::string("не указан")
                            : component.parameter_source))
                    .arg(component.reliable ? tr("устойчиво") : tr("неустойчиво"));
        if (!component.reflection_id.empty()) {
            text += tr("\n    отражение: %1")
                        .arg(QString::fromStdString(component.reflection_id));
        }
        if (!component.spectral_component.empty()) {
            text += tr("\n    спектральная компонента: %1; I(λ₂)/I(λ₁) = %2")
                        .arg(QString::fromStdString(component.spectral_component))
                        .arg(number(component.spectral_ratio, 3));
        }
        if (!component.reliability_reason.empty()) {
            text += tr("\n    причина: %1")
                        .arg(QString::fromStdString(component.reliability_reason));
        }
    }
    return text;
}

void MainWindow::showGroupDetails(int index) {
    if (index < 0 || index >= static_cast<int>(bridge_->sample.groups.size())) {
        return;
    }
    // Карточка группы: подробности видны целиком, без обрезки полей.
    QDialog dialog(this);
    dialog.setWindowTitle(tr("Наблюдаемая группа %1")
                              .arg(static_cast<int>(
                                       bridge_->sample.groups[static_cast<std::size_t>(index)].index) +
                                   1));
    QVBoxLayout* layout = new QVBoxLayout(&dialog);
    QTextEdit* text = new QTextEdit(&dialog);
    text->setReadOnly(true);
    text->setPlainText(groupDetails(index));
    text->setMinimumSize(520, 420);
    layout->addWidget(text);
    QDialogButtonBox* buttons =
        new QDialogButtonBox(QDialogButtonBox::Close, &dialog);
    connect(buttons, &QDialogButtonBox::rejected, &dialog, &QDialog::accept);
    connect(buttons, &QDialogButtonBox::accepted, &dialog, &QDialog::accept);
    layout->addWidget(buttons);
    dialog.exec();
}

QString MainWindow::phaseDetails(const std::string& phase_id) const {
    for (const PhaseModel& model : bridge_->sample.active) {
        if (model.phase.phase_id != phase_id) continue;
        xrd::Cell cell = model.phase.cell;
        for (const xrd::PhaseFit& fit : bridge_->sample.refinement.phases) {
            if (fit.phase_id == phase_id) {
                cell = fit.cell;
                break;
            }
        }
        const double volume = bridge_->phaseCellVolume(model);
        bool known = false;
        const double contribution = bridge_->phaseContribution(phase_id, known);
        const xrd::PhaseQuantity* quantity = nullptr;
        for (const xrd::PhaseQuantity& item : bridge_->sample.quantification.phases) {
            if (item.phase_id == phase_id) quantity = &item;
        }
        QString text = tr("Фаза: %1\nЯчейка (%2): a = %3 Å, b = %4 Å, c = %5 Å, "
                          "α = %6°, β = %7°, γ = %8°\nОбъём ячейки: %9 Å³")
                          .arg(QString::fromStdString(model.phase.phase_id))
                          .arg(QString::fromStdString(
                              xrd::crystalSystemName(model.phase.system)))
                          .arg(number(cell.a, 4))
                          .arg(number(cell.b, 4))
                          .arg(number(cell.c, 4))
                          .arg(number(cell.alpha, 2))
                          .arg(number(cell.beta, 2))
                          .arg(number(cell.gamma, 2))
                          .arg(volume > 0.0 ? number(volume, 1) : tr("неизвестен"));
        if (quantity != nullptr && quantity->has_w) {
            text += tr("\nМассовая доля: %1 % (метод %2, S = %3, I/Ic = %4%5)")
                        .arg(number(quantity->w_percent, 2))
                        .arg(QString::fromStdString(
                            bridge_->sample.quantification.mode))
                        .arg(QString::number(quantity->scale, 'g', 6))
                        .arg(quantity->has_rir
                                 ? QString::number(quantity->rir, 'f', 2)
                                 : tr("—"))
                        .arg(quantity->rir_source.empty()
                                 ? QString()
                                 : tr(", источник: %1")
                                       .arg(QString::fromStdString(quantity->rir_source)));
            text += tr("\nЧисловая определимость: доля определена");
        } else {
            text += tr("\nЧисловая определимость: доля недоступна — %1")
                        .arg(quantity != nullptr && !quantity->reason.empty()
                                ? QString::fromStdString(quantity->reason)
                                : tr("количественный анализ не выполнялся"));
        }
        text += tr("\nВклад в профиль: %1")
                    .arg(known ? tr("%1 %").arg(number(contribution, 1))
                               : tr("не определён (уточнение не выполнялось)"));
        // Уточняемые параметры решётки, ограничения симметрии, источник
        // начальных значений и устойчивость параметров.
        for (const xrd::PhaseProperties& props : bridge_->sample.properties) {
            if (props.phase_id != phase_id) continue;
            if (!props.cell_parameters.empty()) {
                text += tr("\nНезависимые параметры решётки фазы: %1")
                            .arg(joinStrings(props.cell_parameters));
            }
            text += tr("\nУточнено в этом прогоне: %1")
                        .arg(props.cell_refined
                                 ? (props.refined_cell_parameters.empty()
                                        ? tr("да")
                                        : joinStrings(props.refined_cell_parameters))
                                 : tr("нет (ячейка зафиксирована)"));
            if (!props.symmetry_constraints.empty()) {
                text += tr("\nОграничения симметрии: %1")
                            .arg(joinStrings(props.symmetry_constraints, "; "));
            }
            text += tr("\nИсточник начальных значений: %1")
                        .arg(QString::fromStdString(props.initial_values_source));
            // Начальные и конечные значения по каждому параметру решётки и
            // фактический статус каждого параметра.
            if (!props.cell_parameter_details.empty()) {
                text += tr("\nПараметры решётки (начало → конец):");
                for (const xrd::CellParameterResult& item : props.cell_parameter_details) {
                    const bool angle = (item.name == "alpha" || item.name == "beta" ||
                                        item.name == "gamma");
                    const int digits = angle ? 3 : 5;
                    QString status = tr("зафиксирован");
                    if (item.status == "refined") {
                        status = tr("уточнён");
                    } else if (item.status == "unstable") {
                        status = tr("не определён устойчиво");
                    }
                    QString line = tr("\n  %1: %2 → %3 (%4)")
                                       .arg(QString::fromStdString(item.name))
                                       .arg(number(item.initial, digits))
                                       .arg(number(item.final_value, digits))
                                       .arg(status);
                    if (!item.reason.empty()) {
                        line += tr(" — %1").arg(QString::fromStdString(item.reason));
                    }
                    text += line;
                }
            }
            // Число отражений фазы и число уточнённых параметров решётки —
            // разные величины, поэтому они показаны отдельно.
            text += tr("\nОтражений фазы: %1; уточнено параметров решётки: %2")
                        .arg(props.n_reflections)
                        .arg(props.n_refined_parameters);
            if (!props.unstable_parameters.empty()) {
                text += tr("\nДанные не позволяют устойчиво уточнить: %1 — %2")
                            .arg(joinStrings(props.unstable_parameters))
                            .arg(QString::fromStdString(props.unstable_reason));
            }
            break;
        }
        return text;
    }
    return tr("Фаза %1 не найдена в активном наборе.")
        .arg(QString::fromStdString(phase_id));
}

xrd::Profile MainWindow::currentProfile() const {
    // Панели шумоподавления и теоретической дифрактограммы работают с
    // профилем образца: тот же сигнал, что и в расчётах ядра.
    xrd::Profile profile;
    profile.sample_id = bridge_->sample.sample_id;
    profile.source_path = bridge_->sample.path;
    profile.source_kind = "text";
    profile.two_theta_deg = bridge_->sample.x;
    profile.intensity =
        bridge_->sample.raw.empty() ? bridge_->sample.y : bridge_->sample.raw;
    profile.sigma = bridge_->sample.sigma;
    profile.has_sigma = bridge_->sample.has_sigma;
    profile.sigma_reason = bridge_->sample.sigma_reason;
    profile.spectrum = bridge_->sample.spectrum;
    return profile;
}

QString MainWindow::databasePath() const {
    return QString();
}

QString MainWindow::phaseModelPath() const {
    return QString();
}

// --- Импорт файлов -------------------------------------------------------------

void MainWindow::importPaths(const std::vector<std::string>& paths, bool recursive) {
    if (paths.empty()) return;
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи."));
        return;
    }
    // Снимок того, что импортируется: фоновая задача работает с копией
    // списка, а не с изменяемым состоянием окна.
    const std::vector<std::string> snapshot = paths;
    task_import_summary_ = ImportSummary();
    // Импорт идёт в фоне: окно остаётся живым, работают прогресс и отмена.
    // Мост при этом не трогается — мост принадлежит потоку окна, поэтому
    // профиль загружается после задачи.
    startTask(TaskKind::Import, tr("Импорт файлов"),
              [this, snapshot, recursive](xrdqt::ProgressSink& sink) {
                  task_import_summary_ = importer_->importPaths(
                      snapshot, recursive, false,
                      [&sink](int percent, const std::string& message) {
                          sink.report(percent, message);
                      },
                      [&sink]() { return sink.cancelled(); });
              });
}

void MainWindow::showImportSummary(const ImportSummary& summary) {
    if (summary.results.empty()) return;
    QString text;
    for (const ImportResult& result : summary.results) {
        const QString kind = (result.kind == ImportKind::Reference) ? tr("эталон")
                                                                   : tr("измерение");
        QString state;
        if (result.duplicate) {
            state = tr("дубликат");
        } else if (result.ok) {
            state = tr("принято");
        } else {
            state = tr("ошибка");
        }
        if (!text.isEmpty()) text += "\n";
        text += tr("%1 — %2 (%3): %4")
                    .arg(QString::fromStdString(result.path))
                    .arg(state)
                    .arg(kind)
                    .arg(QString::fromStdString(result.message));
    }
    const QString total = tr("Итого: измерений %1, эталонов %2, ошибок %3, дубликатов %4")
                              .arg(summary.measurements)
                              .arg(summary.references)
                              .arg(summary.errors)
                              .arg(summary.duplicates);
    setStatus(total);
    // Подробный отчёт по каждому файлу показывается, когда файлов было
    // несколько или хотя бы один не принят (ошибка либо дубликат).
    if (summary.results.size() > 1 || summary.errors > 0 || summary.duplicates > 0) {
        // Диалог не должен быть выше экрана: при импорте каталога список
        // занимал больше высоты дисплея, и кнопку «OK» было не нажать.
        constexpr std::size_t kMaxShown = 20;
        QString shown = text;
        if (summary.results.size() > kMaxShown) {
            QStringList lines = text.split('\n');
            shown = lines.mid(0, static_cast<int>(kMaxShown)).join('\n');
            shown += tr("\n… и ещё %1 файлов (полный список — в журнале импорта)")
                         .arg(summary.results.size() - kMaxShown);
        }
        QMessageBox::information(this, tr("Импорт файлов"), shown + "\n\n" + total);
    }
}

void MainWindow::applyImportedReferences() {
    // Библиотека эталонов дополняет пул кандидатов: фаза с тем же
    // идентификатором заменяется, новая — добавляется.
    for (const PhaseModel& model : importer_->referenceLibrary()) {
        bool replaced = false;
        for (PhaseModel& existing : reference_pool_) {
            if (existing.phase.phase_id == model.phase.phase_id) {
                existing = model;
                replaced = true;
                break;
            }
        }
        if (!replaced) reference_pool_.push_back(model);
    }
    // Пул переносится в мост и после загрузки нового профиля: загрузка
    // профиля сбрасывает состояние образца, а кандидаты — это база, а не
    // часть образца.
    applyReferencePool();
}

void MainWindow::applyReferencePool() {
    // Пул изменился — прежние результаты помечаются устаревшими.
    bool same = bridge_->sample.candidates_pool.size() == reference_pool_.size();
    if (same) {
        for (std::size_t i = 0; i < reference_pool_.size(); ++i) {
            if (bridge_->sample.candidates_pool[i].phase.phase_id !=
                reference_pool_[i].phase.phase_id) {
                same = false;
                break;
            }
        }
    }
    bridge_->sample.candidates_pool = reference_pool_;
    // Отобранные кандидаты пересчитываются под текущие пики образца.
    bridge_->sample.preselected = Bridge::preselectCandidates(
        bridge_->sample.candidates_pool, bridge_->sample, 0.06, 8);
    if (!same) bridge_->markStale("обновлён пул кандидатов");
    refreshCandidateList();
    updateStaleHint();
}

// --- Фоновые задачи -----------------------------------------------------------

void MainWindow::startTask(TaskKind kind, const QString& title,
                           std::function<void(ProgressSink&)> job) {
    if (runner_->busy()) {
        setStatus(tr("Дождитесь окончания текущей задачи."));
        return;
    }
    task_kind_ = kind;
    setBusy(true);
    progress_->setValue(0);
    progress_->setVisible(true);
    setStatus(tr("%1 — выполняется в фоне…").arg(title));
    runner_->start(std::move(job));
}

void MainWindow::setBusy(bool busy) {
    busy_ = busy;
    // Пока идёт задача, мостом владеет её поток: изменять образец, фон и
    // набор фаз нельзя.
    for (QWidget* widget : locked_widgets_) {
        if (widget != nullptr) widget->setEnabled(!busy);
    }
    for (QAction* action : locked_actions_) {
        if (action != nullptr) action->setEnabled(!busy);
    }
    cancel_button_->setEnabled(busy);
    // Правка мышью по графику тоже меняет образец — на время задачи она
    // выключается, а после задачи восстанавливается.
    if (busy) {
        anchors_before_busy_ = edit_anchors_->isChecked();
        peaks_before_busy_ = edit_peaks_->isChecked();
        const QSignalBlocker blocker_anchors(edit_anchors_);
        const QSignalBlocker blocker_peaks(edit_peaks_);
        edit_anchors_->setChecked(false);
        edit_peaks_->setChecked(false);
        plot_->setEditMode(EditMode::None);
    } else {
        const QSignalBlocker blocker_anchors(edit_anchors_);
        const QSignalBlocker blocker_peaks(edit_peaks_);
        edit_anchors_->setChecked(anchors_before_busy_);
        edit_peaks_->setChecked(peaks_before_busy_);
        if (anchors_before_busy_) {
            plot_->setEditMode(EditMode::Anchors);
        } else if (peaks_before_busy_) {
            plot_->setEditMode(EditMode::Peaks);
        } else {
            plot_->setEditMode(EditMode::None);
        }
    }
}

// --- Показ состояния образца ---------------------------------------------------

void MainWindow::syncUiWithSample() {
    if (!bridge_->sample.loaded) return;
    const QString path = QString::fromStdString(bridge_->sample.path);
    sample_label_->setText(tr("Образец: %1\nточек: %2, 2θ: %3–%4°")
                               .arg(QFileInfo(path).fileName())
                               .arg(bridge_->sample.x.size())
                               .arg(bridge_->sample.x.empty()
                                        ? 0.0
                                        : bridge_->sample.x.front())
                               .arg(bridge_->sample.x.empty()
                                        ? 0.0
                                        : bridge_->sample.x.back()));
    // Режим излучения — из заголовка, если длина волны там есть.
    const int mode_index = bridge_->sample.radiation.has_header_lambda ? 0 : 3;
    {
        const QSignalBlocker blocker(radiation_mode_);
        radiation_mode_->setCurrentIndex(mode_index);
    }
    {
        const QSignalBlocker blocker1(lambda1_);
        const QSignalBlocker blocker2(lambda2_);
        lambda1_->setValue(bridge_->sample.radiation.has_header_lambda
                                ? bridge_->sample.radiation.header_lambda_A
                                : bridge_->sample.radiation.lambda1_A);
        lambda2_->setValue(bridge_->sample.radiation.lambda2_A);
    }
    // Маска нового образца пуста: элементы окна приводятся в соответствие
    // с состоянием.
    {
        const QSignalBlocker blocker(mask_enabled_);
        mask_enabled_->setChecked(false);
    }
    syncControlsFromSample();
    applyRadiation();
    updateRadiationHint();
    // Панели подготовки (шумоподавление, теоретическая дифрактограмма)
    // получают профиль образца.
    denoise_panel_->setProfile(currentProfile());
    theory_panel_->setProfile(currentProfile());
    syncTheorySpectrum();
    refreshAll();
}

void MainWindow::syncControlsFromSample() {
    // Настройки фона и весов показываются из состояния образца: элементы
    // окна не должны расходиться с тем, что считает ядро.
    const QSignalBlocker blocker_method(background_method_);
    const QSignalBlocker blocker_degree(background_degree_);
    const QSignalBlocker blocker_interp(interpolation_);
    const QSignalBlocker blocker_boundary(boundary_);
    const QSignalBlocker blocker_subtract(subtract_background_);
    const QSignalBlocker blocker_weights(weights_scheme_);
    const QSignalBlocker blocker_refine_cell(refine_cell_);
    background_method_->setCurrentText(
        QString::fromStdString(bridge_->sample.background_method));
    background_degree_->setValue(bridge_->sample.background_degree);
    interpolation_->setCurrentText(QString::fromStdString(bridge_->sample.interpolation));
    boundary_->setCurrentText(QString::fromStdString(bridge_->sample.boundary));
    subtract_background_->setChecked(bridge_->sample.subtract_background);
    weights_scheme_->setCurrentIndex(bridge_->sample.weights_scheme ==
                                             "poisson_from_sigma"
                                         ? 1
                                         : 0);
    refine_cell_->setChecked(bridge_->sample.refine_cell);
}

void MainWindow::refreshFileList() {
    file_list_->clear();
    for (const std::string& path : importer_->measurementQueue()) {
        file_list_->addItem(QString::fromStdString(path));
    }
    file_list_->setToolTip(tr("Принято профилей: %1. Мост хранит один образец, "
                               "поэтому в расчёте участвует последний загруженный.")
                               .arg(importer_->measurementQueue().size()));
}

// --- Перетаскивание файлов ----------------------------------------------------

void MainWindow::dragEnterEvent(QDragEnterEvent* event) {
    if (!event->mimeData()->hasUrls()) return;
    // Окно принимает и профиль, и структуру, и каталог с файлами:
    // список поддерживаемых форматов ведёт модуль импорта.
    const QList<QUrl> urls = event->mimeData()->urls();
    for (int i = 0; i < urls.size(); ++i) {
        const QString local = urls.at(i).toLocalFile();
        if (local.isEmpty()) continue;
        xrdqt::ImportKind kind = xrdqt::ImportKind::Measurement;
        const QFileInfo info(local);
        if (info.isDir() || xrdqt::Importer::classify(local.toStdString(), kind)) {
            event->acceptProposedAction();
            return;
        }
    }
}

void MainWindow::dropEvent(QDropEvent* event) {
    const QList<QUrl> urls = event->mimeData()->urls();
    // Обрабатываются все перетащенные элементы, а не только первый.
    std::vector<std::string> paths;
    for (const QUrl& url : urls) {
        const QString local = url.toLocalFile();
        if (!local.isEmpty()) paths.push_back(local.toStdString());
    }
    if (paths.empty()) return;
    if (busy_ || runner_->busy()) {
        setStatus(tr("Дождитесь окончания фоновой задачи — сейчас образец "
                     "менять нельзя."));
        return;
    }
    event->acceptProposedAction();
    // Каталоги раскрываются рекурсивно: внутри могут быть и профили,
    // и структуры.
    importPaths(paths, true);
}

void MainWindow::closeEvent(QCloseEvent* event) {
    if (runner_->busy()) {
        // Закрытие не отменяет вычисление молча: задача прерывается, а
        // окно ждёт её выхода (деструктор исполнителя дожидается потока).
        runner_->cancel();
        setStatus(tr("Задача прерывается…"));
    }
    QMainWindow::closeEvent(event);
}

}  // namespace xrdqt
