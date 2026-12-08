#include "panels/denoise_panel.hpp"

#include <QCheckBox>
#include <QColor>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QList>
#include <QPen>
#include <QPointF>
#include <QPushButton>
#include <QSpinBox>
#include <QVBoxLayout>

#include <QtCharts/QChart>
#include <QtCharts/QChartView>
#include <QtCharts/QLineSeries>
#include <QtCharts/QValueAxis>

#include <algorithm>
#include <cmath>

namespace xrdqt {

namespace {

/// Ширина окна фильтра по умолчанию, ° 2θ (окно 11 точек при шаге 0,02°).
constexpr double kDefaultWindowWidthDeg = 0.22;

/// Порядок полинома по умолчанию.
constexpr int kDefaultPolyOrder = 3;

/// Максимальный порядок полинома в панели.
constexpr int kMaxPolyOrder = 6;

/// Число точек окна по умолчанию (если сетка неизвестна).
constexpr int kDefaultWindowPoints = 11;

/// Число знаков после запятой в подписях.
constexpr int kLabelDecimals = 2;

}  // namespace

DenoisePanel::DenoisePanel(QWidget* parent) : QWidget(parent) {
  buildUi();
}

DenoisePanel::~DenoisePanel() = default;

// --- Построение интерфейса ---------------------------------------------------

void DenoisePanel::buildUi() {
  auto* layout = new QVBoxLayout(this);

  auto* box = new QGroupBox(QStringLiteral("Сглаживание Савицкого–Голэя"), this);
  auto* form = new QFormLayout(box);

  enabled_box_ = new QCheckBox(QStringLiteral("Включить сглаживание"), box);
  enabled_box_->setObjectName("denoiseEnabledBox");
  enabled_box_->setChecked(true);
  enabled_box_->setToolTip(
      QStringLiteral("Отключённое сглаживание оставляет сигнал как есть."));
  form->addRow(enabled_box_);

  width_box_ = new QDoubleSpinBox(box);
  width_box_->setObjectName("denoiseWidthBox");
  width_box_->setDecimals(3);
  width_box_->setRange(0.001, 30.0);
  width_box_->setSingleStep(0.01);
  width_box_->setValue(kDefaultWindowWidthDeg);
  width_box_->setSuffix(QStringLiteral(" ° 2θ"));
  width_box_->setToolTip(
      QStringLiteral("Ширина окна сглаживания в градусах 2θ. Число точек окна "
                     "пересчитывается по шагу сетки активного файла."));
  window_label_ = new QLabel(QStringLiteral("—"), box);
  window_label_->setObjectName("denoiseWindowLabel");
  window_label_->setToolTip(
      QStringLiteral("Фактическое нечётное число точек окна для активного файла."));
  auto* width_row = new QWidget(box);
  auto* width_layout = new QHBoxLayout(width_row);
  width_layout->setContentsMargins(0, 0, 0, 0);
  width_layout->addWidget(width_box_);
  width_layout->addWidget(window_label_);
  width_layout->addStretch(1);
  form->addRow(QStringLiteral("Ширина окна"), width_row);

  order_box_ = new QSpinBox(box);
  order_box_->setObjectName("denoiseOrderBox");
  order_box_->setRange(0, kMaxPolyOrder);
  order_box_->setValue(kDefaultPolyOrder);
  order_box_->setToolTip(
      QStringLiteral("Порядок полинома, которым подгоняется окно."));
  form->addRow(QStringLiteral("Порядок полинома"), order_box_);

  removed_box_ = new QCheckBox(
      QStringLiteral("Показывать удалённую фильтром составляющую"), box);
  removed_box_->setObjectName("denoiseRemovedBox");
  form->addRow(removed_box_);

  noise_label_ = new QLabel(QStringLiteral("Шум не оценён"), box);
  noise_label_->setObjectName("denoiseNoiseLabel");
  form->addRow(QStringLiteral("Оценка шума"), noise_label_);

  layout->addWidget(box);

  auto* buttons = new QHBoxLayout;
  estimate_button_ = new QPushButton(QStringLiteral("Оценить шум"), this);
  estimate_button_->setObjectName("denoiseEstimateButton");
  preview_button_ = new QPushButton(QStringLiteral("Предпросмотр"), this);
  preview_button_->setObjectName("denoisePreviewButton");
  apply_button_ = new QPushButton(QStringLiteral("Применить"), this);
  apply_button_->setObjectName("denoiseApplyButton");
  reset_button_ = new QPushButton(QStringLiteral("Сбросить"), this);
  reset_button_->setObjectName("denoiseResetButton");
  buttons->addWidget(estimate_button_);
  buttons->addWidget(preview_button_);
  buttons->addWidget(apply_button_);
  buttons->addWidget(reset_button_);
  buttons->addStretch(1);
  layout->addLayout(buttons);

  // --- график ---
  chart_view_ = new QtCharts::QChartView(this);
  chart_view_->setObjectName("denoiseChartView");
  chart_ = new QtCharts::QChart();
  chart_->setAnimationOptions(QtCharts::QChart::NoAnimation);
  chart_->setTheme(QtCharts::QChart::ChartThemeLight);
  chart_view_->setChart(chart_);

  axis_x_ = new QtCharts::QValueAxis();
  axis_x_->setTitleText(QStringLiteral("2θ, °"));
  axis_y_ = new QtCharts::QValueAxis();
  axis_y_->setTitleText(QStringLiteral("интенсивность, counts"));
  chart_->addAxis(axis_x_, Qt::AlignBottom);
  chart_->addAxis(axis_y_, Qt::AlignLeft);

  series_raw_ = new QtCharts::QLineSeries();
  series_raw_->setName(QStringLiteral("измеренный профиль"));
  series_raw_->setPen(QPen(QColor(40, 40, 40), 1.0));
  chart_->addSeries(series_raw_);
  series_raw_->attachAxis(axis_x_);
  series_raw_->attachAxis(axis_y_);

  series_background_ = new QtCharts::QLineSeries();
  series_background_->setName(QStringLiteral("фон"));
  series_background_->setPen(QPen(QColor(60, 110, 190), 1.2, Qt::DashLine));
  chart_->addSeries(series_background_);
  series_background_->attachAxis(axis_x_);
  series_background_->attachAxis(axis_y_);

  series_corrected_ = new QtCharts::QLineSeries();
  series_corrected_->setName(QStringLiteral("профиль − фон"));
  series_corrected_->setPen(QPen(QColor(40, 140, 90), 1.0));
  chart_->addSeries(series_corrected_);
  series_corrected_->attachAxis(axis_x_);
  series_corrected_->attachAxis(axis_y_);

  series_smoothed_ = new QtCharts::QLineSeries();
  series_smoothed_->setName(QStringLiteral("сглаженный сигнал"));
  series_smoothed_->setPen(QPen(QColor(200, 60, 60), 1.4));
  chart_->addSeries(series_smoothed_);
  series_smoothed_->attachAxis(axis_x_);
  series_smoothed_->attachAxis(axis_y_);

  // Удалённая составляющая — на отдельной оси: её масштаб другой.
  series_removed_ = new QtCharts::QLineSeries();
  series_removed_->setName(QStringLiteral("удалено фильтром"));
  series_removed_->setPen(QPen(QColor(130, 80, 170), 1.0, Qt::DotLine));
  // Ряд обязан быть в графике: без addSeries он подключается к осям, но не
  // отображается, а Qt печатает предупреждение при старте окна.
  chart_->addSeries(series_removed_);
  axis_removed_ = new QtCharts::QValueAxis();
  axis_removed_->setTitleText(QStringLiteral("удалено фильтром, counts"));
  chart_->addAxis(axis_removed_, Qt::AlignRight);
  series_removed_->attachAxis(axis_x_);
  series_removed_->attachAxis(axis_removed_);
  series_removed_->setVisible(false);
  axis_removed_->setVisible(false);

  layout->addWidget(chart_view_, 1);

  connect(enabled_box_, &QCheckBox::toggled, this, [this](bool) { onPreview(); });
  connect(width_box_,
          static_cast<void (QDoubleSpinBox::*)(double)>(&QDoubleSpinBox::valueChanged),
          this, [this](double) { updateWindowLabel(); });
  connect(order_box_, static_cast<void (QSpinBox::*)(int)>(&QSpinBox::valueChanged),
          this, [this](int) { onPreview(); });
  connect(removed_box_, &QCheckBox::toggled, this, [this](bool) { rebuildChart(); });
  connect(estimate_button_, &QPushButton::clicked, this, &DenoisePanel::onEstimateNoise);
  connect(preview_button_, &QPushButton::clicked, this, &DenoisePanel::onPreview);
  connect(apply_button_, &QPushButton::clicked, this, &DenoisePanel::onApply);
  connect(reset_button_, &QPushButton::clicked, this, &DenoisePanel::onReset);

  updateWindowLabel();
}

// --- Данные ------------------------------------------------------------------

void DenoisePanel::setProfile(const xrd::Profile& profile) {
  profile_ = profile;
  if (background_.size() != profile_.intensity.size()) background_.clear();
  has_result_ = false;
  result_ = xrd::DenoiseResult();
  noise_label_->setText(QStringLiteral("Шум не оценён"));
  updateWindowLabel();
  rebuildChart();
}

void DenoisePanel::setBackground(const std::vector<double>& background) {
  background_ = background;
  rebuildChart();
}

double DenoisePanel::stepDeg() const {
  // Шаг сетки берётся из профиля: ядро уже умеет его считать.
  return profile_.step_mean();
}

double DenoisePanel::windowWidthDeg() const {
  return width_box_ != nullptr ? width_box_->value() : kDefaultWindowWidthDeg;
}

void DenoisePanel::setWindowWidthDeg(double width_deg) {
  if (width_box_ == nullptr) return;
  width_box_->setValue(width_deg);
  updateWindowLabel();
}

int DenoisePanel::polyOrder() const {
  return order_box_ != nullptr ? order_box_->value() : kDefaultPolyOrder;
}

void DenoisePanel::setPolyOrder(int order) {
  if (order_box_ == nullptr) return;
  order_box_->setValue(order);
}

bool DenoisePanel::filteringEnabled() const {
  return enabled_box_ != nullptr ? enabled_box_->isChecked() : true;
}

void DenoisePanel::setFilteringEnabled(bool enabled) {
  if (enabled_box_ == nullptr) return;
  enabled_box_->setChecked(enabled);
}

xrd::DenoiseOptions DenoisePanel::options() const {
  xrd::DenoiseOptions opt;
  opt.enabled = filteringEnabled();
  opt.poly_order = polyOrder();
  // Окно задано в градусах 2θ: число точек считается по шагу сетки файла.
  const int points = windowPointsUsed();
  opt.window_points =
      (points > 0) ? points
                    : (options_.window_points > 0 ? options_.window_points
                                                 : kDefaultWindowPoints);
  return opt;
}

void DenoisePanel::setOptions(const xrd::DenoiseOptions& options) {
  options_.window_points =
      options.window_points > 0 ? options.window_points : kDefaultWindowPoints;
  if (enabled_box_ != nullptr) enabled_box_->setChecked(options.enabled);
  if (order_box_ != nullptr) order_box_->setValue(options.poly_order);
  // Ширина окна в градусах восстанавливается по шагу сетки, если он известен.
  const double step = stepDeg();
  if (step > 0.0 && width_box_ != nullptr) {
    width_box_->setValue(options_.window_points * step);
  }
  updateWindowLabel();
}

int DenoisePanel::windowPointsUsed() const {
  if (profile_.two_theta_deg.size() < 2) return 0;
  return xrd::denoiseWindowPoints(windowWidthDeg(), stepDeg(),
                                  options_.window_points);
}

xrd::DenoiseResult DenoisePanel::denoiseSignal() const {
  return xrd::denoiseSignal(profile_.intensity, options());
}

double DenoisePanel::noiseSigma() const {
  return xrd::estimateNoiseSigma(profile_.intensity);
}

// --- Действия ----------------------------------------------------------------

void DenoisePanel::onEstimateNoise() {
  const double sigma = xrd::estimateNoiseSigma(profile_.intensity);
  if (profile_.intensity.empty()) {
    noise_label_->setText(QStringLiteral("профиль не загружен"));
    return;
  }
  if (!filteringEnabled()) {
    noise_label_->setText(
        QStringLiteral("σ = %1 counts (сглаживание выключено)")
            .arg(QString::number(sigma, 'f', kLabelDecimals)));
    return;
  }
  // Оценка шума после фильтра: разность исходного и сглаженного сигнала.
  const xrd::DenoiseResult result = denoiseSignal();
  const double residual = xrd::estimateNoiseSigma(result.removed);
  noise_label_->setText(
      QStringLiteral("σ = %1 counts → после фильтра %2 counts "
                    "(оценка по удалённой составляющей; она включает и пики, "
                    "поэтому значение — верхняя оценка шума)")
          .arg(QString::number(sigma, 'f', kLabelDecimals),
               QString::number(residual, 'f', kLabelDecimals)));
}

void DenoisePanel::onPreview() {
  if (profile_.intensity.empty()) return;
  result_ = denoiseSignal();
  has_result_ = true;
  rebuildChart();
}

void DenoisePanel::onApply() {
  if (profile_.intensity.empty()) return;
  result_ = denoiseSignal();
  has_result_ = true;
  rebuildChart();
  emit applied(result_);
}

void DenoisePanel::onReset() {
  // Исходные данные не менялись — сбрасываем только показ и результат.
  has_result_ = false;
  result_ = xrd::DenoiseResult();
  noise_label_->setText(QStringLiteral("Шум не оценён"));
  rebuildChart();
  emit reset();
}

// --- График ------------------------------------------------------------------

void DenoisePanel::updateWindowLabel() {
  if (window_label_ == nullptr) return;
  const int points = windowPointsUsed();
  if (points <= 0) {
    window_label_->setText(QStringLiteral("—"));
    return;
  }
  window_label_->setText(
      QStringLiteral("%1 точек (шаг %2 °)")
          .arg(QString::number(points),
               QString::number(stepDeg(), 'f', kLabelDecimals)));
}

void DenoisePanel::rebuildChart() {
  if (chart_ == nullptr) return;
  const std::vector<double>& x = profile_.two_theta_deg;
  const std::vector<double>& y = profile_.intensity;

  QList<QPointF> raw_points;
  QList<QPointF> background_points;
  QList<QPointF> corrected_points;
  QList<QPointF> smoothed_points;
  QList<QPointF> removed_points;
  raw_points.reserve(static_cast<int>(x.size()));
  background_points.reserve(static_cast<int>(x.size()));
  corrected_points.reserve(static_cast<int>(x.size()));
  smoothed_points.reserve(static_cast<int>(x.size()));
  removed_points.reserve(static_cast<int>(x.size()));

  double max_y = 0.0;
  double min_y = 0.0;
  double max_removed = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    const double xx = x[i];
    const double yy = (i < y.size()) ? y[i] : 0.0;
    raw_points.append(QPointF(xx, yy));
    max_y = std::max(max_y, yy);
    min_y = std::min(min_y, yy);
    if (i < background_.size()) {
      background_points.append(QPointF(xx, background_[i]));
      corrected_points.append(QPointF(xx, yy - background_[i]));
      min_y = std::min(min_y, yy - background_[i]);
      max_y = std::max(max_y, yy - background_[i]);
    }
    if (has_result_ && i < result_.smoothed.size()) {
      smoothed_points.append(QPointF(xx, result_.smoothed[i]));
    }
    if (has_result_ && i < result_.removed.size()) {
      removed_points.append(QPointF(xx, result_.removed[i]));
      max_removed = std::max(max_removed, std::fabs(result_.removed[i]));
    }
  }

  series_raw_->replace(raw_points);
  series_background_->replace(background_points);
  series_corrected_->replace(corrected_points);
  series_smoothed_->replace(smoothed_points);
  series_removed_->replace(removed_points);

  const bool show_removed = removed_box_ != nullptr && removed_box_->isChecked();
  series_removed_->setVisible(show_removed);
  axis_removed_->setVisible(show_removed);

  axis_x_->setRange(x.empty() ? 0.0 : x.front(), x.empty() ? 100.0 : x.back());
  axis_y_->setRange(min_y, max_y > min_y ? max_y * 1.1 : min_y + 1.0);
  const double span = (max_removed > 0.0) ? max_removed * 1.2 : 1.0;
  axis_removed_->setRange(-span, span);
}

}  // namespace xrdqt
