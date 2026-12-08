#pragma once

// Панель графика: измеренный профиль, фон, пики, расчётный профиль и линии
// фаз. Работает на QChart; правка фона и пиков — мышью прямо по графику.

#include <QObject>
#include <QPointF>
#include <QVector>

#include <cstddef>

#include <QtCharts/QChart>
#include <QtCharts/QChartView>
#include <QtCharts/QLineSeries>
#include <QtCharts/QScatterSeries>
#include <QtCharts/QValueAxis>

// Классы QtCharts живут в своём пространстве имён; макрос открывает его
// (так же, как в примерах Qt).
QT_CHARTS_USE_NAMESPACE

namespace xrdqt {

class Bridge;

/// Режим работы мыши по графику.
enum class EditMode {
    None,     ///< только просмотр
    Anchors,  ///< правка опорных точек фона
    Peaks,    ///< правка пиков
};

/// Что показывается основной кривой графика.
///
/// Режим — ТОЛЬКО ПОКАЗ: значения интенсивностей при переключении не
/// меняются (численный фильтр и соединение точек на графике работают
/// независимо друг от друга).
enum class DisplayMode {
    Measured,   ///< исходное измерение с фоном
    Corrected,  ///< обработанный эксперимент: I_corr (непрерывная кривая)
};

/// График образца.
class PlotPanel : public QObject {
    Q_OBJECT
public:
    explicit PlotPanel(QWidget* parent = nullptr);
    ~PlotPanel() override;

    /// Виджет с графиком (для компоновки окна).
    QWidget* widget() const { return view_; }
    /// Виджет с разностной кривой.
    QWidget* differenceWidget() const { return difference_view_; }
    /// Перестраивает все ряды по текущему состоянию образца.
    void refresh(const Bridge& bridge);
    /// Перестраивает только разностную кривую.
    void refreshDifference(const Bridge& bridge);
    /// Включает режим правки; None — только просмотр.
    void setEditMode(EditMode mode);
    EditMode editMode() const { return mode_; }
    /// Включает показ разностной кривой.
    void setDifferenceVisible(bool visible);
    /// Вертикальный масштаб разностной кривой (только для показа).
    void setDifferenceScale(double scale);
    double differenceScale() const;
    /// Вертикальное смещение разностной кривой (только для показа).
    ///
    /// Смещение и масштаб применяются к отрисовке: экспортируемые остатки и
    /// метрики от них не зависят.
    void setDifferenceOffset(double offset);
    double differenceOffset() const;
    /// Показать или скрыть кривую остатка ΔI = Iнабл − Iрасч на графике.
    ///
    /// Кривая рисуется на собственной оси справа; на расчёт и экспорт не влияет.
    void setResidualVisible(bool visible);
    /// Видна ли кривая остатка.
    bool residualVisible() const;
    /// Включить упрощение экранной кривой (прореживание точек).
    ///
    /// Прореживание применяется только при отрисовке: расчёт ядра и экспорт
    /// отчёта работают с полным набором точек и не меняются.
    void setDecimationEnabled(bool enabled);
    /// Включено ли упрощение экранной кривой.
    bool decimationEnabled() const;
    /// Явно включить или выключить сглаживание линий при отрисовке.
    void setAntialiasingEnabled(bool enabled);
    /// Включено ли сглаживание сейчас.
    bool antialiasingEnabled() const;
    /// Вернуть автоматический режим сглаживания.
    ///
    /// В автоматическом режиме сглаживание выключается для плотных кривых:
    /// в программной отрисовке оно обходится дорого, а на плотной кривой
    /// почти незаметно.
    void setAntialiasingAuto();
    /// Число точек, реально выведенных на графике (после прореживания).
    int displayedPointCount() const;
    /// Выделяет пик по индексу в списке пиков.
    void selectPeak(int index);
    /// Выделяет наблюдаемую группу (по индексу в списке групп).
    ///
    /// Выделенная группа показывается отдельно: её компоненты (простая,
    /// расширенная или неоднозначная модель) и точки исходного измерения
    /// внутри группы. Это только показ: расчёт и экспорт не меняются.
    void setSelectedGroup(int index);
    /// Индекс выделенной группы (-1 — не выделена).
    int selectedGroup() const { return selected_group_; }
    /// Число точек в серии групп указанного вида.
    ///
    /// Вид: "single" (одна компонента), "extended" (несколько
    /// компонент), "ambiguous" (неоднозначно), "selected" (компоненты
    /// выделенной группы). Это только показ: расчёт и экспорт не меняются.
    int groupSeriesPointCount(const std::string& kind) const;
    /// Что показывать основной кривой: измерение с фоном или обработанный
    /// эксперимент (I_corr).
    ///
    /// Переключение меняет только отображение: массивы интенсивностей
    /// остаются теми же.
    void setDisplayMode(DisplayMode mode);
    DisplayMode displayMode() const { return display_mode_; }
    /// Наложить точки I_corr на обработанный эксперимент.
    void setCorrectedPointsVisible(bool visible);
    bool correctedPointsVisible() const { return corrected_points_visible_; }
    /// Какой остаток показывает разностная кривая: "raw" (ΔI_raw) или
    /// "smooth" (ΔI_smooth).
    void setDifferenceResidualKind(const std::string& kind);
    std::string differenceResidualKind() const { return difference_kind_; }

    /// Показать теоретическую дифрактограмму на графике.
    ///
    /// Профиль берётся из панели «Теоретическая дифрактограмма» и умножается
    /// на коэффициент наложения; пустой список точек убирает ряд с графика.
    void setTheoryProfile(const std::vector<double>& two_theta_deg,
                          const std::vector<double>& intensity, double scale);

signals:
    void anchorsChanged();
    void peaksChanged();
    void peakSelected(int index, double two_theta_deg);

protected:
    bool eventFilter(QObject* watched, QEvent* event) override;

private:
    void rebuildProfile(const Bridge& bridge);
    void rebuildPeaks(const Bridge& bridge);
    void rebuildPhases(const Bridge& bridge);
    void rebuildDifference(const Bridge& bridge);
    void rebuildAnchors(const Bridge& bridge);
    void rebuildGroups(const Bridge& bridge);
    /// Положение графика в координатах 2θ/интенсивность.
    QPointF mapToValue(const QPoint& position) const;
    /// Обновить режим сглаживания под текущее число точек.
    void updateAntialiasing();
    /// Сколько точек оставлять на экране при прореживании.
    std::size_t targetPointCount() const;
    /// Допуск попадания мышью, ° 2θ: не меньше 0,25° и не меньше трёх
    /// пикселей графика (на узком графике 0,25° меньше одного пикселя).
    double hitToleranceDeg() const;
    /// Индекс ближайшего якоря к точке (или -1).
    int nearestAnchor(const QPointF& value) const;
    /// Индекс ближайшего пика к точке (или -1).
    int nearestPeak(const QPointF& value) const;
    /// Ближайший пик с указанием массива: ручной (manual = true) или найденный.
    ///
    /// Ручные пики и найденные лежат в разных массивах, а курсор мыши
    /// должен знать, в каком из них лежит выбранный пик: раньше индекс
    /// ручного пика применялся к списку найденных.
    bool peakAt(const QPointF& value, bool& manual, int& index) const;

    QChartView* view_ = nullptr;
    QChart* chart_ = nullptr;
    QValueAxis* axis_x_ = nullptr;
    QValueAxis* axis_y_ = nullptr;
    QLineSeries* measured_ = nullptr;
    QLineSeries* background_ = nullptr;
    QLineSeries* corrected_ = nullptr;      ///< I_corr: обработанный эксперимент
    QLineSeries* smoothed_ = nullptr;       ///< I_smooth
    QLineSeries* fit_ = nullptr;            ///< I_fit: сумма вкладов над фоном
    QScatterSeries* corrected_points_ = nullptr;  ///< точки I_corr
    QLineSeries* calculated_ = nullptr;
    QLineSeries* theory_ = nullptr;
    QLineSeries* residual_ = nullptr;
    /// Второй остаток полной кривой: ΔI_smooth = I_smooth − I_fit.
    QLineSeries* residual_smooth_ = nullptr;
    QValueAxis* residual_axis_ = nullptr;
    QScatterSeries* peaks_ = nullptr;
    QScatterSeries* anchors_ = nullptr;
    /// Компоненты групп: одна компонента (простая модель), несколько
    /// компонент (расширенная модель) и неоднозначные группы.
    QScatterSeries* group_single_ = nullptr;
    QScatterSeries* group_extended_ = nullptr;
    QScatterSeries* group_ambiguous_ = nullptr;
    /// Компоненты и точки измерения выделенной группы.
    QScatterSeries* group_selected_ = nullptr;
    QScatterSeries* group_points_ = nullptr;
    QVector<QLineSeries*> phase_lines_;
    QChartView* difference_view_ = nullptr;
    QChart* difference_chart_ = nullptr;
    QLineSeries* difference_ = nullptr;
    QLineSeries* difference_zero_ = nullptr;   ///< нулевая линия разностной кривой
    QValueAxis* difference_axis_x_ = nullptr;
    QValueAxis* difference_axis_y_ = nullptr;
    double difference_scale_ = 1.0;    ///< масштаб показа разностной кривой
    double difference_offset_ = 0.0;   ///< смещение показа разностной кривой

    EditMode mode_ = EditMode::None;
    int drag_anchor_ = -1;
    int drag_peak_ = -1;
    /// Перетаскивается ручной пик (true) или найденный (false).
    bool drag_peak_manual_ = false;
    bool pressed_ = false;
    /// Идёт панорамирование графика перетаскиванием (вне режимов правки).
    bool panning_ = false;
    /// Последняя позиция мыши при панорамировании.
    QPoint pan_last_;
    bool residual_visible_ = false;   ///< показывать ли кривую остатка ΔI
    /// Режим основной кривой: измерение с фоном или обработанный эксперимент.
    DisplayMode display_mode_ = DisplayMode::Measured;
    /// Наложить ли точки I_corr на обработанный эксперимент.
    bool corrected_points_visible_ = false;
    /// Какой остаток показывает разностная кривая: "raw" или "smooth".
    std::string difference_kind_ = "raw";
    bool decimation_enabled_ = false; ///< прореживать ли экранную кривую
    bool antialiasing_manual_ = false; ///< сглаживание задано вручную
    bool antialiasing_enabled_ = true; ///< сглаживание сейчас включено
    /// Образец, с которым работает график (правки идут прямо в него).
    Bridge* bridge_ = nullptr;
    /// Индекс выделенной наблюдаемой группы (-1 — не выделена).
    int selected_group_ = -1;
};

}  // namespace xrdqt
