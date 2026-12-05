#include "phases_panel.hpp"

#include <QComboBox>
#include <QObject>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QPushButton>
#include <QTreeWidget>
#include <QVBoxLayout>

namespace xrdqt {

namespace {

/// Число с запятой в качестве десятичного разделителя.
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

/// Ячейка фазы одной строкой: a, b, c и углы.
QString cellText(const xrd::Cell& cell) {
    return QObject::tr("a = %1, b = %2, c = %3 Å; α = %4°, β = %5°, γ = %6°")
        .arg(number(cell.a, 4))
        .arg(number(cell.b, 4))
        .arg(number(cell.c, 4))
        .arg(number(cell.alpha, 2))
        .arg(number(cell.beta, 2))
        .arg(number(cell.gamma, 2));
}

}  // namespace

PhasesPanel::PhasesPanel(QWidget* parent) : QWidget(parent) {
    QVBoxLayout* layout = new QVBoxLayout(this);
    layout->setContentsMargins(6, 6, 6, 6);

    QGroupBox* active_box = new QGroupBox(tr("Активные фазы"), this);
    QVBoxLayout* active_layout = new QVBoxLayout(active_box);
    table_ = new QTreeWidget(active_box);
    table_->setColumnCount(6);
    table_->setHeaderLabels({tr("Фаза"), tr("Ячейка"), tr("V, Å³"),
                              tr("Определимость"), tr("Вклад, %"), tr("w, %")});
    table_->header()->setStretchLastSection(true);
    table_->setRootIsDecorated(false);
    table_->setMinimumHeight(120);
    active_layout->addWidget(table_);
    layout->addWidget(active_box);

    QGroupBox* add_box = new QGroupBox(tr("Добавить фазу в уточнение"), this);
    QFormLayout* add_layout = new QFormLayout(add_box);
    candidates_ = new QComboBox(add_box);
    add_layout->addRow(tr("Кандидат"), candidates_);
    add_button_ = new QPushButton(tr("Добавить выбранную фазу в уточнение"), add_box);
    add_button_->setToolTip(
        tr("Активный набор уточняется совместно с новой фазой, а оставшиеся "
           "кандидаты оцениваются заново: показываются новое изменение Rwp, "
           "новые и эксклюзивные совпадения и причина рекомендации."));
    add_layout->addRow(add_button_);
    hint_ = new QLabel(tr("Кандидаты появляются после загрузки базы эталонов."), add_box);
    hint_->setWordWrap(true);
    add_layout->addRow(hint_);
    layout->addWidget(add_box);

    // Снятие фазы из активного набора: оставшиеся фазы уточняются совместно,
    // а кандидаты оцениваются заново — список пересчитывается.
    QGroupBox* remove_box = new QGroupBox(tr("Снять фазу из уточнения"), this);
    QFormLayout* remove_layout = new QFormLayout(remove_box);
    remove_button_ = new QPushButton(tr("Снять выбранную активную фазу"), remove_box);
    remove_button_->setToolTip(
        tr("Фаза убирается из активного набора, остальные уточняются совместно, "
           "а кандидаты оцениваются заново: список и показатели пересчитываются."));
    remove_layout->addRow(remove_button_);
    layout->addWidget(remove_box);

    connect(add_button_, &QPushButton::clicked, this, &PhasesPanel::onAddClicked);
    connect(remove_button_, &QPushButton::clicked, this, &PhasesPanel::onRemoveClicked);
    connect(table_, &QTreeWidget::itemSelectionChanged, this, [this]() {
        QTreeWidgetItem* item = table_->currentItem();
        if (item == nullptr) return;
        emit phaseSelected(item->text(0));
    });
}

void PhasesPanel::setPhases(const std::vector<xrd::PhaseProperties>& phases) {
    phases_ = phases;
    table_->clear();
    for (const xrd::PhaseProperties& phase : phases_) {
        QTreeWidgetItem* item = new QTreeWidgetItem(table_);
        item->setText(0, QString::fromStdString(phase.phase_id));
        item->setToolTip(0, QString::fromStdString(phase.name));
        item->setText(1, cellText(phase.cell));
        if (!phase.cell_parameters.empty()) {
            // Подробности по параметрам решётки: начало → конец и статус.
            QString details;
            for (const xrd::CellParameterResult& parameter : phase.cell_parameter_details) {
                const bool angle = (parameter.name == "alpha" || parameter.name == "beta" ||
                                    parameter.name == "gamma");
                const int digits = angle ? 3 : 5;
                // Причина фиксации показывается СВОИМИ словами для каждого
                // случая: «задан симметрией», «зафиксирован пользователем» и
                // «зафиксирован спецификацией фазы» — это разные причины,
                // а не одно «зафиксирован».
                QString status;
                if (parameter.status == "refined") {
                    status = tr("уточнён");
                } else if (parameter.status == "unstable") {
                    status = tr("не определён устойчиво");
                } else if (parameter.fix_cause == "symmetry") {
                    status = parameter.linked_to.empty()
                                 ? tr("задан симметрией")
                                 : tr("задан симметрией: %1 = %2")
                                       .arg(QString::fromStdString(parameter.name))
                                       .arg(QString::fromStdString(parameter.linked_to));
                } else if (parameter.fix_cause == "phase_spec") {
                    status = tr("зафиксирован спецификацией фазы");
                } else {
                    status = tr("зафиксирован пользователем");
                }
                details += tr("\n%1: %2 → %3 %4 (%5)")
                               .arg(QString::fromStdString(parameter.name))
                               .arg(number(parameter.initial, digits))
                               .arg(number(parameter.final_value, digits))
                               .arg(QString::fromStdString(parameter.unit))
                               .arg(status);
            }
            item->setToolTip(1, tr("Независимые параметры решётки фазы: %1. "
                                   "Ограничения симметрии: %2. "
                                   "Уточнено в этом прогоне: %3. "
                                   "Задано симметрией: %4. "
                                   "Зафиксировано пользователем: %5. "
                                   "Зафиксировано спецификацией фазы: %6. "
                                   "Источник начальных значений: %7. "
                                   "Отражений фазы: %8; уточнено параметров решётки: %9.%10")
                                 .arg(joinStrings(phase.cell_parameters))
                                 .arg(joinStrings(phase.symmetry_constraints, "; "))
                                 .arg(phase.refined_cell_parameters.empty()
                                          ? tr("нет")
                                          : joinStrings(phase.refined_cell_parameters))
                                 .arg(phase.symmetry_fixed_cell_parameters.empty()
                                          ? tr("нет")
                                          : joinStrings(phase.symmetry_fixed_cell_parameters))
                                 .arg(phase.user_fixed_cell_parameters.empty()
                                          ? tr("нет")
                                          : joinStrings(phase.user_fixed_cell_parameters))
                                 .arg(phase.phase_spec_fixed_cell_parameters.empty()
                                          ? tr("нет")
                                          : joinStrings(phase.phase_spec_fixed_cell_parameters))
                                 .arg(QString::fromStdString(phase.initial_values_source))
                                 .arg(phase.n_reflections)
                                 .arg(phase.n_refined_parameters)
                                 .arg(details));
        }
        if (!phase.unstable_parameters.empty()) {
            item->setToolTip(2, tr("Данные не позволяют устойчиво уточнить: %1 — %2")
                                 .arg(joinStrings(phase.unstable_parameters))
                                 .arg(QString::fromStdString(phase.unstable_reason)));
        }
        item->setText(2, phase.cell_volume_A3 > 0.0
                              ? number(phase.cell_volume_A3, 1)
                              : tr("—"));
        item->setText(3, phase.quantifiable >= 0.0
                              ? number(phase.quantifiable * 100.0, 0) + QStringLiteral(" %")
                              : tr("—"));
        item->setToolTip(3, phase.quantifiable >= 0.0
                               ? tr("Подтверждено %1 сильных линий из %2")
                                     .arg(phase.n_matched)
                                     .arg(phase.n_strong_lines)
                               : tr("Определимость неизвестна: уточнение не выполнялось"));
        item->setText(4, phase.has_contribution
                              ? number(phase.contribution_percent, 1)
                              : tr("—"));
        item->setToolTip(4, phase.has_contribution
                               ? tr("Доля площади пиков фазы в профиле: %1 %")
                                     .arg(number(phase.contribution_percent, 1))
                               : tr("Вклад не определён: уточнение не выполнялось"));
        if (phase.has_mass) {
            item->setText(5, number(phase.mass_percent, 2));
        } else {
            item->setText(5, tr("—"));
        }
        item->setToolTip(5, phase.has_mass
                               ? tr("Массовая доля фазы (Хилл–Хоуард): %1 %")
                                     .arg(number(phase.mass_percent, 2))
                               : (phase.mass_reason.empty()
                                      ? tr("Количественный анализ не выполнялся")
                                      : QString::fromStdString(phase.mass_reason)));
    }
}

void PhasesPanel::setCandidates(const std::vector<std::string>& candidate_ids) {
    const QString current = candidates_->currentText();
    const bool blocked = candidates_->blockSignals(true);
    candidates_->clear();
    for (const std::string& id : candidate_ids) {
        candidates_->addItem(QString::fromStdString(id));
    }
    const int index = candidates_->findText(current);
    if (index >= 0) candidates_->setCurrentIndex(index);
    candidates_->blockSignals(blocked);
    const bool empty = candidate_ids.empty();
    candidates_->setEnabled(!empty);
    add_button_->setEnabled(!empty);
    hint_->setText(empty ? tr("Кандидаты появляются после загрузки базы эталонов.")
                         : tr("После добавления фазы оставшиеся кандидаты "
                              "оцениваются заново."));
}

std::string PhasesPanel::selectedCandidate() const {
    return candidates_->currentText().toStdString();
}

void PhasesPanel::setBusy(bool busy) {
    candidates_->setEnabled(!busy && candidates_->count() > 0);
    add_button_->setEnabled(!busy && candidates_->count() > 0);
    remove_button_->setEnabled(!busy && table_->topLevelItemCount() > 0);
}

void PhasesPanel::onAddClicked() {
    const std::string id = selectedCandidate();
    if (id.empty()) return;
    emit phaseAddRequested(QString::fromStdString(id));
}

void PhasesPanel::onRemoveClicked() {
    QTreeWidgetItem* item = table_->currentItem();
    if (item == nullptr) return;
    emit phaseRemoveRequested(item->text(0));
}

}  // namespace xrdqt
