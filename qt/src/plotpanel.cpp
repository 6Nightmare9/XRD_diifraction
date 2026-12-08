#include "plotpanel.hpp"

#include <QEvent>
#include <algorithm>
#include <cmath>
#include <limits>
#include <QMouseEvent>
#include <QPainter>
#include <QToolTip>

#include <QtCharts/QLineSeries>
#include <QtCharts/QScatterSeries>
#include <QtCharts/QValueAxis>

#include "core_bridge.hpp"

namespace xrdqt {

namespace {
/// Высота линии фазы в долях от максимума профиля.
const double kPhaseLineHeight = 0.45;
/// Минимальная ширина щелчка для добавления точки, пиксели.
const int kClickTolerance = 3;
/// Минимальное число точек на экране при прореживании.
const std::size_t kMinDecimationTarget = 1500;
/// Число экранных точек на один пиксель ширины графика.
const std::size_t kPointsPerPixel = 2;
/// Начиная с этого числа точек сглаживание линий отключается.
const int kAntialiasPointLimit = 1500;

/// Индексы точек, остающихся на экране после прореживания.
///
/// Прореживание ведётся по «минимум–максимум» внутри интервалов: форма пиков
/// сохраняется, а число точек падает. Расчёт ядра и экспорт отчёта при этом
/// не затрагиваются — упрощается только отрисовка.
std::vector<std::size_t> decimationIndices(const std::vector<double>& values,
                                            std::size_t target) {
    const std::size_t n = values.size();
    std::vector<std::size_t> keep;
    if (n == 0) return keep;
    if (target < 4 || n <= target) {
        keep.resize(n);
        for (std::size_t i = 0; i < n; ++i) keep[i] = i;
        return keep;
    }
    const std::size_t buckets = std::max<std::size_t>(1, target / 2);
    const std::size_t chunk = (n + buckets - 1) / buckets;
    keep.reserve(buckets * 2 + 2);
    for (std::size_t begin = 0; begin < n; begin += chunk) {
        const std::size_t end = std::min(n, begin + chunk);
        std::size_t lowest = begin;
        std::size_t highest = begin;
        for (std::size_t i = begin + 1; i < end; ++i) {
            if (values[i] < values[lowest]) lowest = i;
            if (values[i] > values[highest]) highest = i;
        }
        if (lowest <= highest) {
            keep.push_back(lowest);
            keep.push_back(highest);
        } else {
            keep.push_back(highest);
            keep.push_back(lowest);
        }
    }
    std::sort(keep.begin(), keep.end());
    keep.erase(std::unique(keep.begin(), keep.end()), keep.end());
    return keep;
}
}  // namespace

PlotPanel::PlotPanel(QWidget* parent) : QObject(parent) {
    view_ = new QChartView(parent);
    chart_ = new QChart();
    chart_->setAnimationOptions(QChart::NoAnimation);
    chart_->setTheme(QChart::ChartThemeLight);
    view_->setChart(chart_);
    view_->setRenderHint(QPainter::Antialiasing);
    view_->setRubberBand(QChartView::RectangleRubberBand);
    view_->installEventFilter(this);
    // Мышиные события приходят в область просмотра (viewport) — фильтр
    // ставится и туда, иначе правка фона и пиков мышью не срабатывает.
    view_->viewport()->installEventFilter(this);

    axis_x_ = new QValueAxis();
    axis_x_->setTitleText("2θ, °");
    axis_y_ = new QValueAxis();
    axis_y_->setTitleText("интенсивность, counts");
    chart_->addAxis(axis_x_, Qt::AlignBottom);
    chart_->addAxis(axis_y_, Qt::AlignLeft);

    measured_ = new QLineSeries();
    measured_->setName("измеренный профиль");
    chart_->addSeries(measured_);
    measured_->attachAxis(axis_x_);
    measured_->attachAxis(axis_y_);

    background_ = new QLineSeries();
    background_->setName("фон");
    background_->setPen(QPen(QColor(60, 110, 190), 1.2, Qt::DashLine));
    chart_->addSeries(background_);
    background_->attachAxis(axis_x_);
    background_->attachAxis(axis_y_);

    // Обработанный эксперимент: I_corr непрерывной кривой по всем
    // измеренным углам и (по желанию) те же точки точками.
    corrected_ = new QLineSeries();
    corrected_->setName("обработанный эксперимент (I_corr)");
    corrected_->setPen(QPen(QColor(30, 120, 160), 1.3));
    chart_->addSeries(corrected_);
    corrected_->attachAxis(axis_x_);
    corrected_->attachAxis(axis_y_);
    corrected_->setVisible(false);

    smoothed_ = new QLineSeries();
    smoothed_->setName("сглаженный сигнал (I_smooth)");
    smoothed_->setPen(QPen(QColor(60, 160, 120), 1.1, Qt::DashLine));
    chart_->addSeries(smoothed_);
    smoothed_->attachAxis(axis_x_);
    smoothed_->attachAxis(axis_y_);
    smoothed_->setVisible(false);

    fit_ = new QLineSeries();
    fit_->setName("суммарная кривая (I_fit)");
    fit_->setPen(QPen(QColor(200, 60, 60), 1.4, Qt::DashLine));
    chart_->addSeries(fit_);
    fit_->attachAxis(axis_x_);
    fit_->attachAxis(axis_y_);

    corrected_points_ = new QScatterSeries();
    corrected_points_->setName("точки I_corr");
    corrected_points_->setMarkerSize(3.0);
    corrected_points_->setColor(QColor(30, 120, 160, 120));
    chart_->addSeries(corrected_points_);
    corrected_points_->attachAxis(axis_x_);
    corrected_points_->attachAxis(axis_y_);
    corrected_points_->setVisible(false);

    calculated_ = new QLineSeries();
    calculated_->setName("расчётный профиль");
    calculated_->setPen(QPen(QColor(200, 60, 60), 1.4));
    chart_->addSeries(calculated_);
    calculated_->attachAxis(axis_x_);
    calculated_->attachAxis(axis_y_);

    // Теоретическая дифрактограмма из панели теории: появляется только
    // после явного наложения на эксперимент, отдельным цветом.
    theory_ = new QLineSeries();
    theory_->setName("теоретическая дифрактограмма");
    theory_->setPen(QPen(QColor(20, 110, 140), 1.4, Qt::DashLine));
    chart_->addSeries(theory_);
    theory_->attachAxis(axis_x_);
    theory_->attachAxis(axis_y_);
    theory_->setVisible(false);

    residual_ = new QLineSeries();
    residual_->setName("ΔI = Iнабл − Iрасч");
    residual_->setPen(QPen(QColor(130, 80, 170), 1.0, Qt::DotLine));
    chart_->addSeries(residual_);
    residual_axis_ = new QValueAxis();
    residual_axis_->setTitleText("ΔI, counts");
    chart_->addAxis(residual_axis_, Qt::AlignRight);
    residual_->attachAxis(axis_x_);
    residual_->attachAxis(residual_axis_);
    residual_->setVisible(false);
    residual_axis_->setVisible(false);

    // Второй остаток: ΔI_smooth = I_smooth − I_fit. Показываются оба —
    // ΔI_raw сравнивает модель с измерением, ΔI_smooth — с обработанной
    // кривой; по ним видно, чем вызвано расхождение.
    residual_smooth_ = new QLineSeries();
    residual_smooth_->setName("ΔI_smooth = I_smooth − I_fit");
    residual_smooth_->setPen(QPen(QColor(200, 120, 40), 1.0, Qt::DotLine));
    chart_->addSeries(residual_smooth_);
    residual_smooth_->attachAxis(axis_x_);
    residual_smooth_->attachAxis(residual_axis_);
    residual_smooth_->setVisible(false);

    peaks_ = new QScatterSeries();
    peaks_->setName("пики");
    peaks_->setMarkerSize(7.0);
    peaks_->setColor(QColor(30, 140, 90));
    chart_->addSeries(peaks_);
    peaks_->attachAxis(axis_x_);
    peaks_->attachAxis(axis_y_);

    anchors_ = new QScatterSeries();
    anchors_->setName("опорные точки фона");
    anchors_->setMarkerSize(9.0);
    anchors_->setColor(QColor(230, 140, 20));
    chart_->addSeries(anchors_);
    anchors_->attachAxis(axis_x_);
    anchors_->attachAxis(axis_y_);

    // Наблюдаемые группы: по решению группы показываются разными сериями,
    // чтобы было видно, какая часть кривой описана одной компонентой,
    // какая — несколькими, а какая оставлена неоднозначной.
    group_single_ = new QScatterSeries();
    group_single_->setName("группы: одна компонента (простая модель)");
    group_single_->setMarkerSize(6.0);
    group_single_->setColor(QColor(20, 130, 90));
    chart_->addSeries(group_single_);
    group_single_->attachAxis(axis_x_);
    group_single_->attachAxis(axis_y_);

    group_extended_ = new QScatterSeries();
    group_extended_->setName("группы: несколько компонент (расширенная модель)");
    group_extended_->setMarkerSize(6.0);
    group_extended_->setColor(QColor(40, 100, 200));
    chart_->addSeries(group_extended_);
    group_extended_->attachAxis(axis_x_);
    group_extended_->attachAxis(axis_y_);

    group_ambiguous_ = new QScatterSeries();
    group_ambiguous_->setName("группы: неоднозначно");
    group_ambiguous_->setMarkerSize(8.0);
    group_ambiguous_->setColor(QColor(215, 105, 15));
    chart_->addSeries(group_ambiguous_);
    group_ambiguous_->attachAxis(axis_x_);
    group_ambiguous_->attachAxis(axis_y_);

    group_selected_ = new QScatterSeries();
    group_selected_->setName("выделенная группа: компоненты");
    group_selected_->setMarkerSize(11.0);
    group_selected_->setColor(QColor(170, 30, 130));
    chart_->addSeries(group_selected_);
    group_selected_->attachAxis(axis_x_);
    group_selected_->attachAxis(axis_y_);

    group_points_ = new QScatterSeries();
    group_points_->setName("выделенная группа: точки измерения");
    group_points_->setMarkerSize(4.0);
    group_points_->setColor(QColor(60, 60, 60));
    chart_->addSeries(group_points_);
    group_points_->attachAxis(axis_x_);
    group_points_->attachAxis(axis_y_);

    // Разностная кривая — отдельный график под основным (как в Jana2006):
    // своя ось, нулевая линия и симметричный диапазон по остатку.
    difference_view_ = new QChartView(parent);
    difference_chart_ = new QChart();
    difference_chart_->setAnimationOptions(QChart::NoAnimation);
    difference_chart_->setTheme(QChart::ChartThemeLight);
    difference_view_->setChart(difference_chart_);
    difference_view_->setRenderHint(QPainter::Antialiasing);
    difference_axis_x_ = new QValueAxis();
    difference_axis_x_->setTitleText("2θ, °");
    difference_axis_y_ = new QValueAxis();
    difference_axis_y_->setTitleText("ΔI, counts (пунктир — нуль)");
    // Легенда в узкой панели съедает место под график и оставляет подписи осей
    // нечитаемыми: пояснение перенесено в заголовок вертикальной оси.
    difference_chart_->setMargins(QMargins(2, 2, 2, 2));
    difference_chart_->legend()->setVisible(false);
    difference_chart_->addAxis(difference_axis_x_, Qt::AlignBottom);
    difference_chart_->addAxis(difference_axis_y_, Qt::AlignLeft);
    difference_ = new QLineSeries();
    difference_->setName("ΔI = Iнабл − Iрасч");
    difference_->setPen(QPen(QColor(90, 90, 90), 1.0));
    difference_chart_->addSeries(difference_);
    difference_->attachAxis(difference_axis_x_);
    difference_->attachAxis(difference_axis_y_);
    // Нулевая линия: без неё разностную кривую не с чем сравнивать.
    difference_zero_ = new QLineSeries();
    difference_zero_->setName("нулевая линия");
    difference_zero_->setPen(QPen(QColor(160, 60, 60), 1.0, Qt::DashLine));
    difference_chart_->addSeries(difference_zero_);
    difference_zero_->attachAxis(difference_axis_x_);
    difference_zero_->attachAxis(difference_axis_y_);
    // Разностная кривая видна по умолчанию: она показывается вместе с
    // основным графиком и выключается только по желанию пользователя.
    difference_view_->setVisible(true);
}

PlotPanel::~PlotPanel() {
    for (QLineSeries* series : phase_lines_) {
        chart_->removeSeries(series);
        delete series;
    }
    phase_lines_.clear();
}

// --- Перестроение рядов ------------------------------------------------------

void PlotPanel::setTheoryProfile(const std::vector<double>& two_theta_deg,
                                 const std::vector<double>& intensity,
                                 double scale) {
    // Точки задаются одним вызовом replace(): добавление по одной точке
    // заставляет QChart пересчитывать оси на каждом шаге.
    const std::size_t count = std::min(two_theta_deg.size(), intensity.size());
    QList<QPointF> points;
    points.reserve(static_cast<int>(count));
    for (std::size_t i = 0; i < count; ++i) {
        points.append(QPointF(two_theta_deg[i], intensity[i] * scale));
    }
    theory_->replace(points);
    theory_->setVisible(!points.isEmpty());
}

void PlotPanel::rebuildProfile(const Bridge& bridge) {
    const Sample& sample = bridge.sample;

    // Экранную кривую можно прорежить: упрощается только отрисовка, расчёт
    // ядра и экспорт отчёта работают с полным набором точек.
    std::vector<std::size_t> keep;
    if (decimation_enabled_) {
        keep = decimationIndices(sample.y, targetPointCount());
    } else {
        keep.resize(sample.y.size());
        for (std::size_t i = 0; i < sample.y.size(); ++i) keep[i] = i;
    }

    // Точки задаются одним вызовом replace(): добавление по одной точке
    // заставляет QChart пересчитывать оси на каждом шаге, а это квадратичная
    // сложность по числу точек профиля.
    QList<QPointF> measured_points;
    QList<QPointF> background_points;
    QList<QPointF> calculated_points;
    QList<QPointF> residual_points;
    QList<QPointF> residual_smooth_points;
    QList<QPointF> corrected_points;
    QList<QPointF> corrected_scatter;
    QList<QPointF> smoothed_points;
    QList<QPointF> fit_points;
    measured_points.reserve(static_cast<int>(keep.size()));
    background_points.reserve(static_cast<int>(keep.size()));
    // Обработанный эксперимент показывается по ВСЕМ измеренным углам:
    // точки I_corr не прореживаются, поэтому кривая остаётся непрерывной.
    corrected_points.reserve(static_cast<int>(sample.x.size()));
    corrected_scatter.reserve(static_cast<int>(sample.x.size()));
    smoothed_points.reserve(static_cast<int>(keep.size()));
    fit_points.reserve(static_cast<int>(keep.size()));
    // Устаревший результат расчёта не показывается как актуальный: иначе на
    // экране осталась бы прежняя подгонка, не соответствующая текущему фону.
    const bool stale = sample.computation_stale;
    for (const std::size_t i : keep) {
        if (i >= sample.x.size()) break;
        measured_points.append(QPointF(sample.x[i], sample.y[i]));
        if (i < sample.background.size()) {
            background_points.append(QPointF(sample.x[i], sample.background[i]));
        }
        if (i < sample.corrected.size()) {
            corrected_points.append(QPointF(sample.x[i], sample.corrected[i]));
        }
        if (i < sample.smoothed.size()) {
            smoothed_points.append(QPointF(sample.x[i], sample.smoothed[i]));
        }
        if (i < sample.fit_curve.size()) {
            fit_points.append(QPointF(sample.x[i], sample.fit_curve[i]));
        }
        // Расчётная кривая и остаток берутся из ЕДИНОГО результата
        // расчёта: тот же массив, что и в отчёте, поэтому график и экспорт
        // не могут разойтись.
        if (stale) {
            calculated_points.clear();
            residual_points.clear();
        } else if (sample.has_computation) {
            const std::vector<double>& calculated = sample.computation.calculated;
            if (i < calculated.size()) {
                calculated_points.append(QPointF(sample.x[i], calculated[i]));
            }
            const std::vector<double>& residual = sample.computation.residual;
            if (i < residual.size()) {
                residual_points.append(QPointF(sample.x[i], residual[i]));
            }
        } else if (sample.has_refinement) {
            const std::vector<double>& calculated = sample.refinement.calculated;
            if (i < calculated.size()) {
                calculated_points.append(QPointF(sample.x[i], calculated[i]));
            }
            const std::vector<double>& residual = sample.refinement.residual;
            if (i < residual.size()) {
                residual_points.append(QPointF(sample.x[i], residual[i]));
            }
        }
        // Второй остаток: ΔI_smooth = I_smooth − I_fit. Он показывается
        // вместе с ΔI_raw: по разнице видно, что именно даёт сглаживание.
        const std::vector<double>* smooth_residual = nullptr;
        if (sample.has_computation && !sample.computation.residual_smooth.empty()) {
            smooth_residual = &sample.computation.residual_smooth;
        } else if (!sample.residual_smooth.empty()) {
            smooth_residual = &sample.residual_smooth;
        }
        if (smooth_residual != nullptr && i < smooth_residual->size()) {
            residual_smooth_points.append(QPointF(sample.x[i], (*smooth_residual)[i]));
        }
    }
    for (std::size_t i = 0; i < sample.x.size(); ++i) {
        if (i >= sample.corrected.size()) break;
        corrected_scatter.append(QPointF(sample.x[i], sample.corrected[i]));
    }
    measured_->replace(measured_points);
    background_->replace(background_points);
    calculated_->replace(calculated_points);
    residual_->replace(residual_points);
    // Устаревший расчёт скрывается: он описывает прежнее состояние.
    calculated_->setVisible(!stale);
    residual_->setVisible(!stale && residual_visible_);
    residual_smooth_->replace(residual_smooth_points);
    residual_smooth_->setVisible(!stale && residual_visible_);
    // Суммарная кривая I_fit — часть того же расчёта: вместе с расчётным
    // профилем она скрывается, когда результат устарел.
    fit_->setVisible(!stale);
    corrected_->replace(corrected_points);
    corrected_points_->replace(corrected_scatter);
    smoothed_->replace(smoothed_points);
    fit_->replace(fit_points);

    // Режим показа: измерение с фоном или обработанный эксперимент.
    // Переключение — только показ: массивы интенсивностей не меняются.
    const bool corrected_mode = (display_mode_ == DisplayMode::Corrected);
    measured_->setVisible(!corrected_mode);
    background_->setVisible(!corrected_mode);
    corrected_->setVisible(corrected_mode);
    smoothed_->setVisible(corrected_mode);
    corrected_points_->setVisible(corrected_mode && corrected_points_visible_);

    double max_y = 0.0;
    if (corrected_mode) {
        for (const double value : sample.corrected) max_y = std::max(max_y, value);
        for (const double value : sample.fit_curve) max_y = std::max(max_y, value);
    } else {
        for (const double value : sample.y) max_y = std::max(max_y, value);
        for (const double value : sample.fit_curve) max_y = std::max(max_y, value);
    }
    axis_x_->setRange(sample.x.empty() ? 0.0 : sample.x.front(),
                      sample.x.empty() ? 100.0 : sample.x.back());
    axis_y_->setRange(0.0, max_y > 0.0 ? max_y * 1.15 : 1.0);
    if (!antialiasing_manual_) updateAntialiasing();
}

void PlotPanel::rebuildPeaks(const Bridge& bridge) {
    QList<QPointF> points;
    for (const xrd::Peak& peak : bridge.effectivePeaks()) {
        // Высота пика показывается в шкале измерения (I_raw), а не в шкале
        // сигнала за вычетом фона: маркер должен лежать на измеренной
        // кривой.
        const double height = (peak.intensity_raw > 0.0) ? peak.intensity_raw
                                                          : peak.intensity;
        points.append(QPointF(peak.two_theta_deg, height));
    }
    peaks_->replace(points);
}

void PlotPanel::rebuildAnchors(const Bridge& bridge) {
    QList<QPointF> points;
    for (const Anchor& anchor : bridge.sample.anchors) {
        points.append(QPointF(anchor.two_theta_deg, anchor.intensity));
    }
    anchors_->replace(points);
}

void PlotPanel::rebuildGroups(const Bridge& bridge) {
    // Серии по решению группы: простая модель, расширенная модель и
    // неоднозначные группы. Значения не пересчитываются: показываются
    // центры и высоты компонент, посчитанные ядром.
    QList<QPointF> single;
    QList<QPointF> extended;
    QList<QPointF> ambiguous;
    const Sample& sample = bridge.sample;
    for (const ObservedGroupView& group : sample.groups) {
        QList<QPointF>* target = &single;
        if (group.ambiguous) {
            target = &ambiguous;
        } else if (group.components.size() > 1) {
            target = &extended;
        }
        for (const GroupComponentView& component : group.components) {
            target->append(QPointF(component.two_theta_deg, component.height));
        }
    }
    group_single_->replace(single);
    group_extended_->replace(extended);
    group_ambiguous_->replace(ambiguous);
    group_single_->setVisible(!single.isEmpty());
    group_extended_->setVisible(!extended.isEmpty());
    group_ambiguous_->setVisible(!ambiguous.isEmpty());

    // Выделенная группа: её компоненты и точки исходного измерения.
    QList<QPointF> selected;
    QList<QPointF> points;
    if (selected_group_ >= 0 &&
        selected_group_ < static_cast<int>(sample.groups.size())) {
        const ObservedGroupView& group =
            sample.groups[static_cast<std::size_t>(selected_group_)];
        for (const GroupComponentView& component : group.components) {
            selected.append(QPointF(component.two_theta_deg, component.height));
        }
        for (const std::size_t index : group.points) {
            if (index >= sample.x.size() || index >= sample.raw.size()) continue;
            points.append(QPointF(sample.x[index], sample.raw[index]));
        }
    }
    group_selected_->replace(selected);
    group_points_->replace(points);
    group_selected_->setVisible(!selected.isEmpty());
    group_points_->setVisible(!points.isEmpty());
}

void PlotPanel::rebuildPhases(const Bridge& bridge) {
    for (QLineSeries* series : phase_lines_) {
        chart_->removeSeries(series);
        delete series;
    }
    phase_lines_.clear();
    const Sample& sample = bridge.sample;
    double max_y = 0.0;
    for (const double value : sample.y) max_y = std::max(max_y, value);
    if (max_y <= 0.0) return;

    // Линии фаз берём из результата уточнения (если есть) либо считаем
    // по эталону: d → 2θ по Брэггу.
    for (std::size_t p = 0; p < sample.active.size(); ++p) {
        const PhaseModel& model = sample.active[p];
        QLineSeries* series = new QLineSeries();
        series->setName(QString::fromStdString(model.label));
        const QColor colors[] = {QColor(200, 60, 60), QColor(40, 120, 200),
                                 QColor(40, 160, 80), QColor(190, 130, 30),
                                 QColor(130, 80, 190)};
        series->setPen(QPen(colors[p % 5], 1.0));
        double rel_max = 0.0;
        for (const double value : model.phase.reference_intensities) {
            rel_max = std::max(rel_max, value);
        }
        if (rel_max <= 0.0) rel_max = 1.0;
        const double lambda = bridge.sample.radiation.primaryWavelength();
        QList<QPointF> points;
        for (std::size_t k = 0; k < model.phase.hkl.size(); ++k) {
            const double d = xrd::dSpacing(model.phase.system, model.phase.cell,
                                            model.phase.hkl[k]);
            if (!(d > 0.0)) continue;
            double two_theta = 0.0;
            if (!xrd::twoThetaBragg(d, lambda, two_theta)) continue;
            const double rel = (k < model.phase.reference_intensities.size())
                                   ? model.phase.reference_intensities[k] / rel_max
                                   : 1.0;
            const double height = max_y * kPhaseLineHeight * rel;
            points.append(QPointF(two_theta, 0.0));
            points.append(QPointF(two_theta, height));
            // NaN разрывает ломаную: без него соседние отражения соединяются
            // наклонными линиями и полоса фаз выглядит неверно.
            points.append(QPointF(two_theta, std::numeric_limits<double>::quiet_NaN()));
        }
        series->replace(points);
        chart_->addSeries(series);
        series->attachAxis(axis_x_);
        series->attachAxis(axis_y_);
        // Скрытие фазы в легенде — только показ: на расчёт и экспорт не влияет.
        if (p < sample.phase_visible.size()) {
            series->setVisible(sample.phase_visible[p] != 0);
        }
        phase_lines_.push_back(series);
    }
}

void PlotPanel::rebuildDifference(const Bridge& bridge) {
    const Sample& sample = bridge.sample;
    QList<QPointF> points;
    double limit = 0.0;
    // Какой остаток показывается: ΔI_raw (по измерению) или ΔI_smooth (по
    // обработанной кривой). Основной — ΔI_raw: он сравнивает модель с
    // измерением, а не с его обработанной версией.
    const std::vector<double>* residual_source = nullptr;
    if (difference_kind_ == "smooth") {
        if (!sample.residual_smooth.empty()) {
            residual_source = &sample.residual_smooth;
        } else if (sample.has_computation) {
            residual_source = &sample.computation.residual_smooth;
        }
    }
    if (residual_source == nullptr) {
        if (sample.has_computation) {
            residual_source = &sample.computation.residual;
        } else if (sample.has_refinement) {
            residual_source = &sample.refinement.residual;
        }
    }
    if (sample.computation_stale) residual_source = nullptr;
    if (residual_source != nullptr) {
        // Масштаб и смещение — только для показа: экспортируемые остатки
        // (результат расчёта) от них не зависят.
        const std::vector<double> shown =
            differenceCurveForDisplay(*residual_source, difference_scale_,
                                      difference_offset_);
        for (std::size_t i = 0; i < shown.size() && i < sample.x.size(); ++i) {
            points.append(QPointF(sample.x[i], shown[i]));
            if (std::isfinite(shown[i])) {
                limit = std::max(limit, std::fabs(shown[i]));
            }
        }
    }
    difference_->replace(points);
    // Нулевая линия — на всём диапазоне 2θ, как в Jana2006.
    const double x_from = sample.x.empty() ? 0.0 : sample.x.front();
    const double x_to = sample.x.empty() ? 100.0 : sample.x.back();
    difference_zero_->replace(QList<QPointF>() << QPointF(x_from, 0.0)
                                                << QPointF(x_to, 0.0));
    if (limit > 0.0) {
        // Симметричный диапазон вокруг нуля: положительная и отрицательная
        // части остатка показываются в одном масштабе.
        const double bound = limit * 1.15;
        difference_axis_y_->setRange(-bound, bound);
    } else {
        difference_axis_y_->setRange(-1.0, 1.0);
    }
    difference_axis_x_->setRange(x_from, x_to);
}

void PlotPanel::refresh(const Bridge& bridge) {
    bridge_ = const_cast<Bridge*>(&bridge);
    rebuildProfile(bridge);
    rebuildPeaks(bridge);
    rebuildAnchors(bridge);
    rebuildGroups(bridge);
    rebuildPhases(bridge);
    rebuildDifference(bridge);
}

void PlotPanel::refreshDifference(const Bridge& bridge) {
    rebuildDifference(bridge);
}

void PlotPanel::setEditMode(EditMode mode) {
    mode_ = mode;
    view_->setCursor(mode == EditMode::None ? Qt::ArrowCursor : Qt::CrossCursor);
}

void PlotPanel::setDifferenceVisible(bool visible) {
    difference_view_->setVisible(visible);
}

void PlotPanel::setDifferenceScale(double scale) {
    if (!(scale > 0.0)) return;
    difference_scale_ = scale;
    if (bridge_ != nullptr) rebuildDifference(*bridge_);
}

double PlotPanel::differenceScale() const {
    return difference_scale_;
}

void PlotPanel::setDifferenceOffset(double offset) {
    difference_offset_ = offset;
    if (bridge_ != nullptr) rebuildDifference(*bridge_);
}

double PlotPanel::differenceOffset() const {
    return difference_offset_;
}

void PlotPanel::setResidualVisible(bool visible) {
    residual_visible_ = visible;
    residual_->setVisible(visible);
    residual_axis_->setVisible(visible);
}

bool PlotPanel::residualVisible() const {
    return residual_visible_;
}

void PlotPanel::setDecimationEnabled(bool enabled) {
    if (decimation_enabled_ == enabled) return;
    decimation_enabled_ = enabled;
    // Перестроение рядов: прореживание применяется к экранной кривой.
    if (bridge_ != nullptr) refresh(*bridge_);
}

bool PlotPanel::decimationEnabled() const {
    return decimation_enabled_;
}

int PlotPanel::displayedPointCount() const {
    return measured_ ? static_cast<int>(measured_->count()) : 0;
}

void PlotPanel::setAntialiasingEnabled(bool enabled) {
    antialiasing_manual_ = true;
    antialiasing_enabled_ = enabled;
    view_->setRenderHint(QPainter::Antialiasing, enabled);
}

bool PlotPanel::antialiasingEnabled() const {
    return antialiasing_enabled_;
}

void PlotPanel::setAntialiasingAuto() {
    antialiasing_manual_ = false;
    updateAntialiasing();
}

void PlotPanel::updateAntialiasing() {
    // На плотной кривой сглаживание почти незаметно, а в программной
    // отрисовке стоит дорого: для больших профилей оно отключается.
    const int points = measured_ ? static_cast<int>(measured_->count()) : 0;
    antialiasing_enabled_ = points <= kAntialiasPointLimit;
    view_->setRenderHint(QPainter::Antialiasing, antialiasing_enabled_);
}

std::size_t PlotPanel::targetPointCount() const {
    const int width = view_ != nullptr ? view_->viewport()->width() : 0;
    const std::size_t by_width =
        static_cast<std::size_t>(std::max(1, width)) * kPointsPerPixel;
    return std::max(kMinDecimationTarget, by_width);
}

void PlotPanel::setDisplayMode(DisplayMode mode) {
    if (display_mode_ == mode) return;
    display_mode_ = mode;
    // Только показ: перестроение рядов не меняет ни одного значения
    // интенсивности (численный фильтр и соединение точек независимы).
    if (bridge_ != nullptr) rebuildProfile(*bridge_);
}

void PlotPanel::setCorrectedPointsVisible(bool visible) {
    corrected_points_visible_ = visible;
    if (bridge_ != nullptr) rebuildProfile(*bridge_);
}

void PlotPanel::setDifferenceResidualKind(const std::string& kind) {
    difference_kind_ = kind.empty() ? "raw" : kind;
    if (bridge_ != nullptr) rebuildDifference(*bridge_);
}

int PlotPanel::groupSeriesPointCount(const std::string& kind) const {
    const QScatterSeries* series = nullptr;
    if (kind == "single") {
        series = group_single_;
    } else if (kind == "extended") {
        series = group_extended_;
    } else if (kind == "ambiguous") {
        series = group_ambiguous_;
    } else if (kind == "selected") {
        series = group_selected_;
    } else if (kind == "points") {
        series = group_points_;
    }
    if (series == nullptr) return 0;
    return static_cast<int>(series->count());
}

void PlotPanel::setSelectedGroup(int index) {
    selected_group_ = index;
    if (bridge_ != nullptr) rebuildGroups(*bridge_);
}

void PlotPanel::selectPeak(int index) {
    if (bridge_ == nullptr) return;
    const std::vector<xrd::Peak> peaks = bridge_->effectivePeaks();
    if (index < 0 || index >= static_cast<int>(peaks.size())) return;
    emit peakSelected(index, peaks[static_cast<std::size_t>(index)].two_theta_deg);
}

// --- Работа с мышью -----------------------------------------------------------

QPointF PlotPanel::mapToValue(const QPoint& position) const {
    if (!measured_ || measured_->count() == 0) return QPointF();
    return chart_->mapToValue(position, measured_);
}

double PlotPanel::hitToleranceDeg() const {
    // Допуск не меньше трёх пикселей: на узком графике фиксированные
    // 0,25° меньше ширины пикселя, и узел нельзя было выбрать.
    if (axis_x_ == nullptr || view_ == nullptr) return 0.25;
    const double span = axis_x_->max() - axis_x_->min();
    const int width = view_->viewport()->width();
    if (width <= 0 || span <= 0.0) return 0.25;
    const double per_pixel = span / static_cast<double>(width);
    return std::max(0.25, 3.0 * per_pixel);
}

int PlotPanel::nearestAnchor(const QPointF& value) const {
    if (bridge_ == nullptr) return -1;
    const Sample& sample = bridge_->sample;
    int best = -1;
    double best_distance = hitToleranceDeg();   // градусы 2θ
    for (std::size_t i = 0; i < sample.anchors.size(); ++i) {
        const double distance =
            std::fabs(sample.anchors[i].two_theta_deg - value.x());
        if (distance < best_distance) {
            best_distance = distance;
            best = static_cast<int>(i);
        }
    }
    return best;
}

int PlotPanel::nearestPeak(const QPointF& value) const {
    bool manual = false;
    int index = -1;
    if (!peakAt(value, manual, index)) return -1;
    return index;
}

bool PlotPanel::peakAt(const QPointF& value, bool& manual, int& index) const {
    manual = false;
    index = -1;
    if (bridge_ == nullptr) return false;
    const Sample& sample = bridge_->sample;
    bool found = false;
    double best_distance = hitToleranceDeg();
    // Ручные пики имеют приоритет: в списке они заменяют близкие найденные.
    for (std::size_t i = 0; i < sample.manual_peaks.size(); ++i) {
        const double distance =
            std::fabs(sample.manual_peaks[i].two_theta_deg - value.x());
        if (distance < best_distance) {
            best_distance = distance;
            index = static_cast<int>(i);
            manual = true;
            found = true;
        }
    }
    if (found) return true;
    for (std::size_t i = 0; i < sample.peaks.size(); ++i) {
        const double distance =
            std::fabs(sample.peaks[i].two_theta_deg - value.x());
        if (distance < best_distance) {
            best_distance = distance;
            index = static_cast<int>(i);
            manual = false;
            found = true;
        }
    }
    return found;
}

bool PlotPanel::eventFilter(QObject* watched, QEvent* event) {
    if (watched != view_ && watched != view_->viewport()) return false;
    if (mode_ == EditMode::None) {
        // Вне режимов правки график панорамируется перетаскиванием.
        if (event->type() == QEvent::MouseButtonPress) {
            QMouseEvent* mouse = static_cast<QMouseEvent*>(event);
            if (mouse->button() == Qt::LeftButton) {
                panning_ = true;
                pan_last_ = mouse->pos();
                return true;
            }
        } else if (event->type() == QEvent::MouseMove && panning_) {
            QMouseEvent* mouse = static_cast<QMouseEvent*>(event);
            chart_->scroll(-(mouse->pos().x() - pan_last_.x()), 0);
            pan_last_ = mouse->pos();
            return true;
        } else if (event->type() == QEvent::MouseButtonRelease) {
            panning_ = false;
            return true;
        }
        return false;
    }

    if (event->type() == QEvent::MouseButtonPress) {
        QMouseEvent* mouse = static_cast<QMouseEvent*>(event);
        const QPointF value = mapToValue(mouse->pos());
        pressed_ = true;
        if (mouse->button() == Qt::LeftButton) {
            if (mode_ == EditMode::Anchors) {
                const int index = nearestAnchor(value);
                if (index >= 0) {
                    drag_anchor_ = index;
                } else {
                    bridge_->pushUndoState();
                    Anchor anchor;
                    anchor.two_theta_deg = value.x();
                    anchor.intensity = value.y();
                    bridge_->sample.anchors.push_back(anchor);
                    drag_anchor_ = static_cast<int>(bridge_->sample.anchors.size()) - 1;
                    emit anchorsChanged();
                }
            } else if (mode_ == EditMode::Peaks) {
                bool manual = false;
                int index = -1;
                if (peakAt(value, manual, index)) {
                    drag_peak_ = index;
                    drag_peak_manual_ = manual;
                } else {
                    bridge_->pushUndoState();
                    ManualPeak peak;
                    peak.two_theta_deg = value.x();
                    peak.intensity = value.y();
                    peak.fwhm_deg = 0.15;
                    bridge_->sample.manual_peaks.push_back(peak);
                    drag_peak_ = static_cast<int>(bridge_->sample.manual_peaks.size()) - 1;
                    drag_peak_manual_ = true;
                    emit peaksChanged();
                }
            }
        } else if (mouse->button() == Qt::RightButton) {
            if (mode_ == EditMode::Anchors) {
                const int index = nearestAnchor(value);
                if (index >= 0) {
                    bridge_->pushUndoState();
                    bridge_->sample.anchors.erase(
                        bridge_->sample.anchors.begin() + index);
                    emit anchorsChanged();
                }
            } else if (mode_ == EditMode::Peaks) {
                bool manual = false;
                int index = -1;
                if (peakAt(value, manual, index)) {
                    bridge_->pushUndoState();
                    if (manual) {
                        bridge_->sample.manual_peaks.erase(
                            bridge_->sample.manual_peaks.begin() + index);
                    } else {
                        bridge_->sample.peaks.erase(bridge_->sample.peaks.begin() + index);
                    }
                    emit peaksChanged();
                }
            }
        }
        return true;
    }
    if (event->type() == QEvent::MouseMove && pressed_) {
        QMouseEvent* mouse = static_cast<QMouseEvent*>(event);
        const QPointF value = mapToValue(mouse->pos());
        if (drag_anchor_ >= 0 && drag_anchor_ <
                                     static_cast<int>(bridge_->sample.anchors.size())) {
            bridge_->sample.anchors[drag_anchor_].two_theta_deg = value.x();
            bridge_->sample.anchors[drag_anchor_].intensity = value.y();
            emit anchorsChanged();
        } else if (drag_peak_manual_ && drag_peak_ >= 0 &&
                   drag_peak_ < static_cast<int>(bridge_->sample.manual_peaks.size())) {
            bridge_->sample.manual_peaks[drag_peak_].two_theta_deg = value.x();
            bridge_->sample.manual_peaks[drag_peak_].intensity = value.y();
            emit peaksChanged();
        } else if (!drag_peak_manual_ && drag_peak_ >= 0 &&
                   drag_peak_ < static_cast<int>(bridge_->sample.peaks.size())) {
            bridge_->sample.peaks[drag_peak_].two_theta_deg = value.x();
            bridge_->sample.peaks[drag_peak_].intensity = value.y();
            emit peaksChanged();
        }
        return true;
    }
    if (event->type() == QEvent::MouseButtonRelease) {
        pressed_ = false;
        drag_anchor_ = -1;
        drag_peak_ = -1;
        drag_peak_manual_ = false;
        return true;
    }
    return false;
}

}  // namespace xrdqt
