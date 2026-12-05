#include "theory_panel.hpp"

#include <QCheckBox>
#include <QComboBox>
#include <QFont>
#include <QGridLayout>
#include <QImage>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QFileInfo>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QPainter>
#include <QPaintEvent>
#include <QPolygonF>
#include <QSizePolicy>
#include <QPushButton>
#include <QTableWidget>
#include <QTableWidgetItem>
#include <QVBoxLayout>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>

#include "xrd/crystal.hpp"
#include "xrd/reference.hpp"

namespace xrdqt {

/// Штриховая диаграмма отражений.
///
/// Отражения приходят из ядра (core/src/theory.cpp): панель только рисует их
/// положение и относительную интенсивность — второй копии расчёта нет.
class ReflectionStickView : public QWidget {
public:
    explicit ReflectionStickView(QWidget* parent = nullptr) : QWidget(parent) {
        setMinimumHeight(150);
        setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Expanding);
    }

    /// Задаёт отражения для отрисовки.
    void setReflections(const std::vector<xrd::TheoryReflection>& reflections) {
        reflections_ = reflections;
        update();
    }

protected:
    void paintEvent(QPaintEvent* event) override {
        Q_UNUSED(event)
        QPainter painter(this);
        painter.fillRect(rect(), QColor(252, 252, 252));
        if (reflections_.empty()) {
            painter.setPen(QColor(120, 120, 120));
            painter.drawText(rect(), Qt::AlignCenter,
                             tr("Штриховая диаграмма появится после расчёта"));
            return;
        }
        double min_x = 0.0;
        double max_x = 0.0;
        double max_i = 0.0;
        for (const xrd::TheoryReflection& reflection : reflections_) {
            min_x = std::min(min_x, reflection.two_theta_deg);
            max_x = std::max(max_x, reflection.two_theta_deg);
            max_i = std::max(max_i, reflection.intensity);
        }
        if (max_x <= min_x) max_x = min_x + 1.0;
        if (max_i <= 0.0) max_i = 1.0;
        const QRectF area = QRectF(rect()).adjusted(38.0, 10.0, -10.0, -24.0);
        painter.setPen(QPen(QColor(120, 120, 120)));
        painter.drawLine(QPointF(area.left(), area.bottom()),
                         QPointF(area.right(), area.bottom()));
        painter.drawLine(QPointF(area.left(), area.top()),
                         QPointF(area.left(), area.bottom()));
        painter.setPen(QPen(QColor(30, 90, 160)));
        for (const xrd::TheoryReflection& reflection : reflections_) {
            const double x = area.left() +
                             (reflection.two_theta_deg - min_x) / (max_x - min_x) *
                                 area.width();
            const double height = reflection.intensity / max_i * area.height();
            painter.drawLine(QPointF(x, area.bottom()),
                             QPointF(x, area.bottom() - height));
        }
        painter.setPen(QColor(80, 80, 80));
        painter.drawText(QRectF(area.left(), area.bottom() + 2.0, area.width(), 18.0),
                         Qt::AlignCenter,
                         tr("%1…%2 ° 2θ, %3 отражений")
                             .arg(min_x, 0, 'f', 1)
                             .arg(max_x, 0, 'f', 1)
                             .arg(reflections_.size()));
    }

private:
    std::vector<xrd::TheoryReflection> reflections_;
};

namespace {

/// Количество знаков после запятой в выводе чисел.
QString num(double value, int digits = 4) {
    return QString::number(value, 'f', digits);
}

}  // namespace

TheoryPanel::TheoryPanel(QWidget* parent) : QWidget(parent) {
    QVBoxLayout* layout = new QVBoxLayout(this);
    layout->setContentsMargins(6, 6, 6, 6);

    QLabel* title = new QLabel(tr("Теоретическая дифрактограмма"), this);
    QFont title_font = title->font();
    title_font.setBold(true);
    title->setFont(title_font);
    layout->addWidget(title);

    QGridLayout* grid = new QGridLayout();
    formula_ = new QLineEdit(this);
    formula_->setPlaceholderText(tr("например SrCo2Fe16O27"));
    group_ = new QLineEdit(this);
    group_->setPlaceholderText(tr("194 или P6_3/mmc"));
    cell_a_ = new QDoubleSpinBox(this);
    cell_a_->setRange(0.0, 100.0);
    cell_a_->setDecimals(4);
    cell_a_->setValue(5.44);
    cell_c_ = new QDoubleSpinBox(this);
    cell_c_->setRange(0.0, 200.0);
    cell_c_->setDecimals(4);
    cell_c_->setValue(20.7);
    source_ = new QComboBox(this);
    source_->addItem(tr("Ручной ввод (состав + группа + ячейка)"), "manual");
    const std::vector<std::pair<std::string, std::string>> templates = xrd::theoryStructureTemplates();
    for (const auto& item : templates) {
        source_->addItem(QString::fromStdString(item.second),
                         QString::fromStdString(item.first));
    }
    source_->addItem(tr("Файл CIF"), "cif");
    // Длинные названия источников структуры не должны растягивать панель:
    // при стандартном размере окна правая колонка и так тесна.
    source_->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
    source_->setMinimumContentsLength(18);
    source_->setMaxVisibleItems(12);
    cif_path_ = new QLineEdit(this);
    cif_path_->setPlaceholderText(tr("путь к .cif"));
    cif_path_->setEnabled(false);

    wavelength_ = new QDoubleSpinBox(this);
    wavelength_->setRange(0.1, 5.0);
    wavelength_->setDecimals(5);
    wavelength_->setValue(1.54184);
    range_min_ = new QDoubleSpinBox(this);
    range_min_->setRange(0.0, 180.0);
    range_min_->setDecimals(2);
    range_min_->setValue(5.0);
    range_max_ = new QDoubleSpinBox(this);
    range_max_->setRange(0.0, 180.0);
    range_max_->setDecimals(2);
    range_max_->setValue(95.0);
    step_ = new QDoubleSpinBox(this);
    step_->setRange(0.001, 1.0);
    step_->setDecimals(4);
    step_->setValue(0.02);
    fwhm_ = new QDoubleSpinBox(this);
    fwhm_->setRange(0.01, 2.0);
    fwhm_->setDecimals(4);
    fwhm_->setValue(0.15);
    doublet_ = new QCheckBox(tr("Дублет Cu Kα1/Kα2"), this);
    doublet_ratio_ = new QDoubleSpinBox(this);
    doublet_ratio_->setRange(0.0, 1.0);
    doublet_ratio_->setDecimals(3);
    doublet_ratio_->setValue(0.5);
    radiation_label_ = new QLabel(tr("Излучение: как в образце (не задано)"), this);
    radiation_label_->setWordWrap(true);

    int row = 0;
    grid->addWidget(new QLabel(tr("Формула:"), this), row, 0);
    grid->addWidget(formula_, row++, 1, 1, 2);
    grid->addWidget(new QLabel(tr("Пространственная группа:"), this), row, 0);
    grid->addWidget(group_, row++, 1, 1, 2);
    grid->addWidget(new QLabel(tr("a, Å:"), this), row, 0);
    grid->addWidget(cell_a_, row, 1);
    grid->addWidget(new QLabel(tr("c, Å:"), this), row, 2);
    grid->addWidget(cell_c_, row++, 3);
    grid->addWidget(new QLabel(tr("Источник структуры:"), this), row, 0);
    grid->addWidget(source_, row++, 1, 1, 3);
    grid->addWidget(new QLabel(tr("Файл CIF:"), this), row, 0);
    grid->addWidget(cif_path_, row++, 1, 1, 3);
    grid->addWidget(new QLabel(tr("λ, Å:"), this), row, 0);
    grid->addWidget(wavelength_, row, 1);
    grid->addWidget(new QLabel(tr("Диапазон 2θ, °:"), this), row, 2);
    grid->addWidget(range_min_, row, 3);
    grid->addWidget(range_max_, row++, 4);
    grid->addWidget(new QLabel(tr("Шаг, °:"), this), row, 0);
    grid->addWidget(step_, row, 1);
    grid->addWidget(new QLabel(tr("Уширение FWHM, °:"), this), row, 2);
    grid->addWidget(fwhm_, row, 3);
    grid->addWidget(doublet_, row++, 4);
    grid->addWidget(new QLabel(tr("Kα2 : Kα1:"), this), row, 0);
    grid->addWidget(doublet_ratio_, row++, 1);
    grid->addWidget(radiation_label_, row++, 1, 1, 3);
    layout->addLayout(grid);

    QHBoxLayout* buttons = new QHBoxLayout();
    calculate_button_ = new QPushButton(tr("Рассчитать"), this);
    QPushButton* like_button = new QPushButton(tr("Как у измерения"), this);
    QPushButton* overlay_button = new QPushButton(tr("Наложить на эксперимент"), this);
    QPushButton* scale_button = new QPushButton(tr("Подобрать масштаб"), this);
    QPushButton* hkl_button = new QPushButton(tr("Показать hkl"), this);
    add_button_ = new QPushButton(tr("Добавить в кандидаты"), this);
    QPushButton* csv_button = new QPushButton(tr("Экспорт CSV"), this);
    QPushButton* png_button = new QPushButton(tr("Экспорт PNG"), this);
    buttons->addWidget(calculate_button_);
    buttons->addWidget(like_button);
    buttons->addWidget(overlay_button);
    buttons->addWidget(scale_button);
    buttons->addWidget(hkl_button);
    buttons->addWidget(add_button_);
    buttons->addWidget(csv_button);
    buttons->addWidget(png_button);
    layout->addLayout(buttons);

    status_ = new QLabel(tr("Заполните состав, группу и параметры ячейки."), this);
    status_->setWordWrap(true);
    layout->addWidget(status_);

    stick_view_ = new ReflectionStickView(this);
    layout->addWidget(stick_view_);

    hkl_table_ = new QTableWidget(this);
    hkl_table_->setColumnCount(6);
    hkl_table_->setHorizontalHeaderLabels({tr("h"), tr("k"), tr("l"), tr("d, Å"),
                                          tr("2θ, °"), tr("I, %")});
    hkl_table_->horizontalHeader()->setStretchLastSection(true);
    hkl_table_->setVisible(false);
    layout->addWidget(hkl_table_);

    connect(calculate_button_, &QPushButton::clicked, this, &TheoryPanel::onCalculate);
    connect(like_button, &QPushButton::clicked, this, &TheoryPanel::onLikeMeasurement);
    connect(overlay_button, &QPushButton::clicked, this, &TheoryPanel::onOverlay);
    connect(scale_button, &QPushButton::clicked, this, &TheoryPanel::onFitScale);
    connect(hkl_button, &QPushButton::clicked, this, &TheoryPanel::onShowHkl);
    connect(add_button_, &QPushButton::clicked, this, &TheoryPanel::addToCandidates);
    connect(csv_button, &QPushButton::clicked, this, &TheoryPanel::onExportCsv);
    connect(png_button, &QPushButton::clicked, this, &TheoryPanel::onExportPng);
    connect(source_, qOverload<int>(&QComboBox::currentIndexChanged), this, [this](int) {
        cif_path_->setEnabled(source_->currentData().toString() == "cif");
    });
}

void TheoryPanel::setSpectrum(const std::vector<xrd::SpectrumComponent>& spectrum,
                                 const std::string& description) {
    spectrum_ = spectrum;
    spectrum_text_ = QString::fromStdString(description);
    if (spectrum_.empty()) {
        radiation_label_->setText(tr("Излучение: как в образце (не задано)"));
        return;
    }
    // Показываются обе длины волн и отношение интенсивностей: для дублета
    // это два положения ОДНОГО отражения при общей площади.
    QString text = tr("Излучение расчёта: %1").arg(spectrum_text_);
    if (spectrum_.size() > 1) {
        text += tr(" | λ₁ = %1 Å, λ₂ = %2 Å, I(λ₂)/I(λ₁) = %3")
                    .arg(num(spectrum_[0].wavelength_A, 5))
                    .arg(num(spectrum_[1].wavelength_A, 5))
                    .arg(num(spectrum_[1].intensity_ratio, 3));
    } else {
        text += tr(" | λ = %1 Å").arg(num(spectrum_[0].wavelength_A, 5));
    }
    radiation_label_->setText(text);
}

void TheoryPanel::setProfile(const xrd::Profile& profile) {
    profile_ = profile;
    if (profile.size() > 0) {
        range_min_->setValue(profile.two_theta_min());
        range_max_->setValue(profile.two_theta_max());
        if (profile.step_mean() > 0.0) step_->setValue(profile.step_mean());
        const std::optional<double> lambda = profile.wavelength_A();
        if (lambda.has_value()) wavelength_->setValue(*lambda);
    }
}

xrd::TheoryRequest TheoryPanel::buildRequest() const {
    xrd::TheoryRequest request;
    request.formula = formula_->text().toStdString();
    request.space_group = group_->text().toStdString();
    request.cell_a = cell_a_->value();
    request.cell_c = cell_c_->value();
    request.wavelength_A = wavelength_->value();
    request.two_theta_min_deg = range_min_->value();
    request.two_theta_max_deg = range_max_->value();
    request.step_deg = step_->value();
    request.fwhm_deg = fwhm_->value();
    request.doublet = doublet_->isChecked();
    request.doublet_ratio = doublet_ratio_->value();
    if (!spectrum_.empty()) {
        // Единый источник излучения: теория считается по тому же спектру,
        // что и поиск фаз и уточнение.
        request.spectrum = spectrum_;
        request.wavelength_A = spectrum_.front().wavelength_A;
        request.doublet = spectrum_.size() > 1;
        if (request.doublet) {
            request.doublet_ratio = spectrum_[1].intensity_ratio;
            request.wavelength2_A = spectrum_[1].wavelength_A;
        }
    }
    const QString source = source_->currentData().toString();
    if (source == "cif") {
        request.cif_path = cif_path_->text().toStdString();
    } else if (source != "manual") {
        request.structure_template = source.toStdString();
    }
    return request;
}

void TheoryPanel::updateStatus(const QString& text) {
    status_->setText(text);
}

void TheoryPanel::onCalculate() {
    const xrd::TheoryResult result = xrd::calculateTheory(buildRequest());
    result_ = result;
    overlay_scale_ = 0.0;
    if (!result.ok) {
        updateStatus(tr("Расчёт не выполнен: %1").arg(QString::fromStdString(result.error)));
        add_button_->setEnabled(false);
        emit calculated(result_);
        return;
    }
    // ZKnown: в режиме «состав + группа + ячейка» число формульных единиц
    // не определяется, и в сводке печаталось Z = 0, хотя в допущениях было
    // принято Z = 1. Теперь пишется, что Z не определено.
    const QString z_text = result.z > 0 ? QString::number(result.z)
                                         : tr("не определено (принято Z = 1)");
    QString text = tr("Рассчитано: %1 отражений, режим «%2», группа %3 (%4), Z = %5, "
                       "объём %6 Å³.")
                     .arg(result.reflections.size())
                     .arg(QString::fromStdString(result.mode))
                     .arg(result.space_group_number)
                     .arg(QString::fromStdString(result.space_group_symbol))
                     .arg(z_text)
                     .arg(num(result.volume_A3, 2));
    if (!result.structure_provenance.empty()) {
        text += tr("\nСтруктура: %1")
                    .arg(QString::fromStdString(result.structure_provenance));
    }
    for (const std::string& item : result.assumptions) {
        text += tr("\nДопущение: %1").arg(QString::fromStdString(item));
    }
    for (const std::string& item : result.warnings) {
        text += tr("\nПредупреждение: %1").arg(QString::fromStdString(item));
    }
    updateStatus(text);
    add_button_->setEnabled(true);
    fillHklTable();
    stick_view_->setReflections(result_.reflections);
    emit calculated(result_);
}

void TheoryPanel::onLikeMeasurement() {
    if (profile_.size() == 0) {
        updateStatus(tr("Активный образец не загружен."));
        return;
    }
    range_min_->setValue(profile_.two_theta_min());
    range_max_->setValue(profile_.two_theta_max());
    if (profile_.step_mean() > 0.0) step_->setValue(profile_.step_mean());
    const std::optional<double> lambda = profile_.wavelength_A();
    if (lambda.has_value()) wavelength_->setValue(*lambda);
    updateStatus(tr("Угловая сетка и спектр перенесены из активного образца."));
}

double TheoryPanel::leastSquaresScale() const {
    if (result_.profile.empty() || profile_.intensity.empty()) return 0.0;
    const std::size_t n = std::min(result_.profile.size(), profile_.intensity.size());
    double numerator = 0.0;
    double denominator = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        numerator += profile_.intensity[i] * result_.profile[i];
        denominator += result_.profile[i] * result_.profile[i];
    }
    if (denominator <= 0.0) return 0.0;
    return numerator / denominator;
}

void TheoryPanel::onFitScale() {
    if (!result_.ok) {
        updateStatus(tr("Сначала рассчитайте дифрактограмму."));
        return;
    }
    overlay_scale_ = leastSquaresScale();
    updateStatus(tr("Масштаб подобран по МНК: %1 (теория приведена к эксперименту).")
                     .arg(num(overlay_scale_, 6)));
    emit overlayApplied(overlay_scale_, result_);
}

void TheoryPanel::onOverlay() {
    if (!result_.ok) {
        updateStatus(tr("Сначала рассчитайте дифрактограмму."));
        return;
    }
    if (overlay_scale_ <= 0.0) {
        overlay_scale_ = leastSquaresScale();
    }
    updateStatus(tr("Наложение: коэффициент %1. Эксперимент, исходная теория и "
                     "уточнённый расчёт показаны на графике.")
                     .arg(num(overlay_scale_, 6)));
    emit overlayApplied(overlay_scale_, result_);
}

void TheoryPanel::fillHklTable() {
    hkl_table_->setRowCount(static_cast<int>(result_.reflections.size()));
    for (std::size_t i = 0; i < result_.reflections.size(); ++i) {
        const xrd::TheoryReflection& item = result_.reflections[i];
        const int row = static_cast<int>(i);
        hkl_table_->setItem(row, 0, new QTableWidgetItem(QString::number(item.h)));
        hkl_table_->setItem(row, 1, new QTableWidgetItem(QString::number(item.k)));
        hkl_table_->setItem(row, 2, new QTableWidgetItem(QString::number(item.l)));
        hkl_table_->setItem(row, 3, new QTableWidgetItem(num(item.d_A, 5)));
        hkl_table_->setItem(row, 4, new QTableWidgetItem(num(item.two_theta_deg, 4)));
        hkl_table_->setItem(row, 5, new QTableWidgetItem(num(item.intensity, 2)));
    }
}

void TheoryPanel::onShowHkl() {
    if (!result_.ok) {
        updateStatus(tr("Сначала рассчитайте дифрактограмму."));
        return;
    }
    fillHklTable();
    hkl_table_->setVisible(!hkl_table_->isVisible());
    updateStatus(tr("Показано отражений: %1.").arg(result_.reflections.size()));
}

void TheoryPanel::addToCandidates() {
    if (!result_.ok) {
        updateStatus(tr("Сначала рассчитайте дифрактограмму."));
        return;
    }
    xrd::ReferencePhase phase;
    phase.phase_id = "THEORY-" +
                      (formula_->text().isEmpty() ? std::string("calc")
                                                   : formula_->text().toStdString());
    phase.name = phase.phase_id;
    phase.source = "theory-panel";
    phase.system = xrd::crystalSystemFor(result_.crystal_system, phase.cell);
    phase.cell = result_.cell;
    for (const xrd::TheoryReflection& item : result_.reflections) {
        if (item.systematic_absent) continue;
        xrd::Hkl hkl;
        hkl.h = item.h;
        hkl.k = item.k;
        hkl.l = item.l;
        phase.hkl.push_back(hkl);
        phase.reference_intensities.push_back(item.intensity);
    }
    if (phase.hkl.empty()) {
        updateStatus(tr("Нет разрешённых отражений — добавлять нечего."));
        return;
    }
    updateStatus(tr("Фаза %1 готова: отражений %2. Добавьте её в кандидаты.")
                     .arg(QString::fromStdString(phase.phase_id))
                     .arg(phase.hkl.size()));
    emit phaseReady(phase);
}

void TheoryPanel::onExportCsv() {
    if (!result_.ok) {
        updateStatus(tr("Сначала рассчитайте дифрактограмму."));
        return;
    }
    const QString path = QFileDialog::getSaveFileName(this, tr("Экспорт CSV"),
                                                    QString(), tr("CSV (*.csv)"));
    if (path.isEmpty()) return;
    std::ofstream out(path.toStdString(), std::ios::binary);
    if (!out) {
        updateStatus(tr("Не удалось создать файл: %1").arg(path));
        return;
    }
    out << "h,k,l,d_A,two_theta_deg,intensity_percent,component\n";
    for (const xrd::TheoryReflection& item : result_.reflections) {
        out << item.h << ',' << item.k << ',' << item.l << ',' << item.d_A << ','
            << item.two_theta_deg << ',' << item.intensity << ',' << item.component << '\n';
    }
    updateStatus(tr("Экспортировано в %1.").arg(path));
}

void TheoryPanel::onExportPng() {
    if (!result_.ok || result_.two_theta_deg.empty()) {
        updateStatus(tr("Сначала рассчитайте дифрактограмму."));
        return;
    }
    const QString path = QFileDialog::getSaveFileName(this, tr("Экспорт PNG"),
                                                    QString(), tr("PNG (*.png)"));
    if (path.isEmpty()) return;
    QImage image(1200, 700, QImage::Format_RGB32);
    image.fill(QColor(255, 255, 255));
    QPainter painter(&image);
    painter.setPen(QPen(QColor(30, 60, 120), 1));
    painter.drawRect(60, 20, 1080, 620);
    double max_value = 0.0;
    for (const double value : result_.profile) max_value = std::max(max_value, value);
    if (max_value <= 0.0) max_value = 1.0;
    const double min_angle = result_.two_theta_deg.front();
    const double max_angle = result_.two_theta_deg.back();
    const double span = (max_angle - min_angle) > 0.0 ? (max_angle - min_angle) : 1.0;
    QPolygonF polyline;
    for (std::size_t i = 0; i < result_.two_theta_deg.size() && i < result_.profile.size(); ++i) {
        const double x = 60.0 + 1080.0 * (result_.two_theta_deg[i] - min_angle) / span;
        const double y = 640.0 - 620.0 * (overlay_scale_ > 0.0 ? result_.profile[i] * overlay_scale_
                                                                   : result_.profile[i] / max_value);
        polyline << QPointF(x, y);
    }
    painter.drawPolyline(polyline);
    painter.setPen(QColor(0, 0, 0));
    painter.drawText(70, 45, QString::fromStdString(result_.mode));
    painter.end();
    if (!image.save(path)) {
        updateStatus(tr("Не удалось сохранить PNG: %1").arg(path));
        return;
    }
    updateStatus(tr("График сохранён: %1").arg(path));
}

}  // namespace xrdqt
