#pragma once

// Панель «Шумоподавление»: настройка и контроль сглаживания Савицкого–Голэя.
//
// Панель самостоятельна: она не знает про главное окно и не меняет исходные
// данные. Настройки (ширина окна в градусах 2θ, порядок полинома) передаются
// в вычислительное ядро (xrd/denoise.hpp) — собственной научной формулы в
// панели нет. Результат отдаётся вызывающему коду сигналом applied, кнопка
// «Сбросить» возвращает исходные данные.
//
// Правило применения фильтра (общее для ядра и окна): сглаженный сигнал
// используется для просмотра профиля и для детекции пиков; количественное
// уточнение выполняется по несглаженным наблюдениям с согласованным фоном.

#include <QMetaType>
#include <QWidget>

#include <vector>

#include "xrd/denoise.hpp"
#include "xrd/profile.hpp"

QT_BEGIN_NAMESPACE
class QCheckBox;
class QDoubleSpinBox;
class QLabel;
class QPushButton;
class QSpinBox;
QT_END_NAMESPACE

namespace QtCharts {
class QChart;
class QChartView;
class QLineSeries;
class QValueAxis;
}  // namespace QtCharts

namespace xrdqt {

/// Панель шумоподавления профиля.
class DenoisePanel : public QWidget {
    Q_OBJECT
public:
    explicit DenoisePanel(QWidget* parent = nullptr);
    ~DenoisePanel() override;

    /// Задаёт профиль: сигнал, сетка 2θ и шаг для пересчёта окна в точки.
    /// Исходные данные панель копирует и не меняет.
    void setProfile(const xrd::Profile& profile);
    /// Задаёт фон профиля (вычитается из сигнала для показа и детекции).
    void setBackground(const std::vector<double>& background);
    /// Текущие настройки фильтра.
    xrd::DenoiseOptions options() const;
    /// Задаёт настройки фильтра; ширина окна пересчитывается в градусы 2θ
    /// по шагу сетки активного файла (если сетка известна).
    void setOptions(const xrd::DenoiseOptions& options);
    /// Ширина окна фильтра, ° 2θ.
    double windowWidthDeg() const;
    void setWindowWidthDeg(double width_deg);
    /// Порядок полинома окна.
    int polyOrder() const;
    void setPolyOrder(int order);
    /// Включено ли сглаживание.
    bool filteringEnabled() const;
    void setFilteringEnabled(bool enabled);

    /// Результат фильтрации по текущим настройкам; состояние панели не меняется.
    xrd::DenoiseResult denoiseSignal() const;
    /// Оценка шума исходного сигнала, counts.
    double noiseSigma() const;
    /// Фактическое нечётное число точек окна для активного файла
    /// (0 — профиль не задан).
    int windowPointsUsed() const;
    /// Шаг сетки активного файла, ° 2θ (0 — профиль не задан).
    double stepDeg() const;

public slots:
    /// Оценить шум исходного сигнала и показать оценку в панели.
    void onEstimateNoise();
    /// Предпросмотр: посчитать результат и показать его на графике.
    void onPreview();
    /// Применить: отдать результат вызывающему коду сигналом applied.
    void onApply();
    /// Сбросить: вернуть исходные данные (сигнал reset).
    void onReset();

signals:
    /// Фильтр применён — вызывающий код забирает result.smoothed.
    void applied(const xrd::DenoiseResult& result);
    /// Данные сброшены — вызывающий код возвращает исходный сигнал.
    void reset();

private:
    /// Создаёт элементы управления и график.
    void buildUi();
    /// Обновить подпись с фактическим числом точек окна.
    void updateWindowLabel();
    /// Перестроить ряды графика по текущему состоянию.
    void rebuildChart();

    QtCharts::QChartView* chart_view_ = nullptr;
    QtCharts::QChart* chart_ = nullptr;
    QtCharts::QValueAxis* axis_x_ = nullptr;
    QtCharts::QValueAxis* axis_y_ = nullptr;
    QtCharts::QValueAxis* axis_removed_ = nullptr;
    QtCharts::QLineSeries* series_raw_ = nullptr;
    QtCharts::QLineSeries* series_background_ = nullptr;
    QtCharts::QLineSeries* series_corrected_ = nullptr;
    QtCharts::QLineSeries* series_smoothed_ = nullptr;
    QtCharts::QLineSeries* series_removed_ = nullptr;

    QCheckBox* enabled_box_ = nullptr;
    QDoubleSpinBox* width_box_ = nullptr;
    QSpinBox* order_box_ = nullptr;
    QLabel* window_label_ = nullptr;
    QLabel* noise_label_ = nullptr;
    QCheckBox* removed_box_ = nullptr;
    QPushButton* estimate_button_ = nullptr;
    QPushButton* preview_button_ = nullptr;
    QPushButton* apply_button_ = nullptr;
    QPushButton* reset_button_ = nullptr;

    xrd::Profile profile_;                 ///< копия профиля (исходные данные не меняются)
    std::vector<double> background_;      ///< фон профиля (копия)
    xrd::DenoiseOptions options_;         ///< запасные настройки (шаг сетки неизвестен)
    bool has_result_ = false;             ///< посчитан ли результат для показа
    xrd::DenoiseResult result_;           ///< последний результат фильтрации
};

}  // namespace xrdqt

Q_DECLARE_METATYPE(xrd::DenoiseResult)
