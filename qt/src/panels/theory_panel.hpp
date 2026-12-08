#pragma once

// Панель теоретической дифрактограммы.
//
// Расчёт выполняет ядро (xrd::calculateTheory, core/src/theory.cpp) — панель
// только собирает запрос, показывает результат и отдаёт его окну. Второй
// копии научной формулы в интерфейсе нет.

#include <QObject>
#include <QString>
#include <QWidget>

#include <string>
#include <vector>

#include "xrd/profile.hpp"
#include "xrd/theory.hpp"

class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QLabel;
class QLineEdit;
class QPushButton;
class QTableWidget;

namespace xrdqt {

/// Штриховая диаграмма отражений (определена в theory_panel.cpp).
class ReflectionStickView;

/// Панель расчёта теоретической дифрактограммы активного образца.
class TheoryPanel : public QWidget {
    Q_OBJECT
public:
    explicit TheoryPanel(QWidget* parent = nullptr);

    /// Задаёт профиль, для которого рассчитывается дифрактограмма.
    void setProfile(const xrd::Profile& profile);
    /// Задаёт спектр излучения образца.
    ///
    /// Панель считает теорию по ТОМУ ЖЕ излучению, что выбрано для поиска
    /// фаз и уточнения: одного источника излучения на весь расчёт.
    void setSpectrum(const std::vector<xrd::SpectrumComponent>& spectrum,
                     const std::string& description);
    /// Добавляет рассчитанную фазу в пул кандидатов окна.
    void addToCandidates();

    /// Коэффициент наложения теории на эксперимент (масштаб по МНК).
    double overlayScale() const { return overlay_scale_; }
    /// Результат последнего расчёта.
    const xrd::TheoryResult& result() const { return result_; }

signals:
    /// Теоретическая дифрактограмма рассчитана.
    void calculated(const xrd::TheoryResult& result);
    /// Теория наложена на эксперимент с коэффициентом масштаба.
    void overlayApplied(double scale, const xrd::TheoryResult& result);
    /// Рассчитанная фаза готова к добавлению в кандидаты.
    void phaseReady(const xrd::ReferencePhase& phase);

private slots:
    void onCalculate();
    void onLikeMeasurement();
    void onOverlay();
    void onFitScale();
    void onShowHkl();
    void onExportCsv();
    void onExportPng();

private:
    xrd::TheoryRequest buildRequest() const;
    void updateStatus(const QString& text);
    void fillHklTable();
    /// Масштаб теории по методу наименьших квадратов (точки сравниваются
    /// на общей угловой сетке).
    double leastSquaresScale() const;

    xrd::Profile profile_;
    xrd::TheoryResult result_;
    /// Спектр излучения образца (пусто — считаем по полям панели).
    std::vector<xrd::SpectrumComponent> spectrum_;
    /// Описание спектра для интерфейса.
    QString spectrum_text_;
    double overlay_scale_ = 0.0;

    QLineEdit* formula_ = nullptr;
    QLineEdit* group_ = nullptr;
    QDoubleSpinBox* cell_a_ = nullptr;
    QDoubleSpinBox* cell_c_ = nullptr;
    QComboBox* source_ = nullptr;
    QLineEdit* cif_path_ = nullptr;
    QDoubleSpinBox* wavelength_ = nullptr;
    QDoubleSpinBox* range_min_ = nullptr;
    QDoubleSpinBox* range_max_ = nullptr;
    QDoubleSpinBox* step_ = nullptr;
    QDoubleSpinBox* fwhm_ = nullptr;
    QCheckBox* doublet_ = nullptr;
    QDoubleSpinBox* doublet_ratio_ = nullptr;
    QLabel* status_ = nullptr;
    /// Строка с выбранным излучением (единый источник для всего расчёта).
    QLabel* radiation_label_ = nullptr;
    QTableWidget* hkl_table_ = nullptr;
    /// Штриховая диаграмма отражений теоретической дифрактограммы.
    ReflectionStickView* stick_view_ = nullptr;
    QPushButton* calculate_button_ = nullptr;
    QPushButton* add_button_ = nullptr;
};

}  // namespace xrdqt
