#include "panels/groups_panel.hpp"

#include <QHeaderView>
#include <QLabel>
#include <QTreeWidget>
#include <QTreeWidgetItem>
#include <QVBoxLayout>

namespace xrdqt {

namespace {

/// Число с запятой в качестве десятичного разделителя (для интерфейса).
QString number(double value, int precision) {
    QString text = QString::number(value, 'f', precision);
    text.replace('.', ',');
    return text;
}

}  // namespace

GroupsPanel::GroupsPanel(QWidget* parent) : QWidget(parent) {
    QVBoxLayout* layout = new QVBoxLayout(this);
    layout->setContentsMargins(0, 0, 0, 0);

    tree_ = new QTreeWidget(this);
    tree_->setColumnCount(8);
    tree_->setHeaderLabels({QStringLiteral("№"), QStringLiteral("2θ, °"),
                            QStringLiteral("I, counts"), QStringLiteral("FWHM, °"),
                            QStringLiteral("решение"), QStringLiteral("компонент"),
                            QStringLiteral("площадь"), QStringLiteral("признак")});
    tree_->setRootIsDecorated(true);
    // Столбцы по содержимому: иначе решение «одна компонента» обрезается
    // и смысл группы не читается.
    tree_->header()->setSectionResizeMode(QHeaderView::ResizeToContents);
    tree_->header()->setStretchLastSection(true);
    layout->addWidget(tree_, 1);

    hint_ = new QLabel(tr("Группы появятся после совместной подгонки по всей "
                          "кривой."),
                        this);
    hint_->setWordWrap(true);
    hint_->setSizePolicy(QSizePolicy::Ignored, QSizePolicy::Preferred);
    layout->addWidget(hint_);

    connect(tree_, &QTreeWidget::itemSelectionChanged, this,
            &GroupsPanel::onSelectionChanged);
    connect(tree_, &QTreeWidget::itemDoubleClicked, this,
            &GroupsPanel::onItemActivated);
}

void GroupsPanel::setGroups(const std::vector<ObservedGroupView>& groups) {
    groups_ = groups;
    const bool blocked = tree_->blockSignals(true);
    tree_->clear();
    for (const ObservedGroupView& group : groups_) {
        QTreeWidgetItem* item = new QTreeWidgetItem(tree_);
        item->setText(0, QString::number(static_cast<int>(group.index) + 1));
        item->setText(1, number(group.two_theta_deg, 3));
        item->setText(2, number(group.intensity, 0));
        item->setText(3, number(group.fwhm_deg, 3));
        item->setText(4, QString::fromStdString(groupDecisionLabel(group)));
        item->setText(5, QString::number(static_cast<int>(group.components.size())));
        item->setText(6, number(group.total_area, 1));
        item->setText(7, group.ambiguous
                             ? tr("неоднозначно")
                             : tr("устойчиво"));
        item->setToolTip(4, QString::fromStdString(group.decision_reason));
        if (group.ambiguous && !group.ambiguity_reason.empty()) {
            item->setToolTip(7, QString::fromStdString(group.ambiguity_reason));
        }
        // Компоненты группы: центр, высота, ширина, площадь и признак
        // надёжности каждой.
        for (const GroupComponentView& component : group.components) {
            QTreeWidgetItem* entry = new QTreeWidgetItem(item);
            entry->setText(1, number(component.two_theta_deg, 3));
            entry->setText(2, number(component.height, 1));
            entry->setText(3, number(component.fwhm_deg, 3));
            entry->setText(5, QString::fromStdString(component.id));
            entry->setText(6, number(component.area, 1));
            entry->setText(7, component.reliable ? tr("устойчиво")
                                                 : tr("неустойчиво"));
            QString note = tr("Источник параметров: %1")
                               .arg(QString::fromStdString(component.parameter_source));
            if (!component.reflection_id.empty()) {
                note += tr("\nОтражение: %1")
                            .arg(QString::fromStdString(component.reflection_id));
            }
            if (!component.spectral_component.empty()) {
                note += tr("\nСпектральная компонента: %1; I(λ₂)/I(λ₁) = %2")
                            .arg(QString::fromStdString(component.spectral_component))
                            .arg(number(component.spectral_ratio, 3));
            }
            if (!component.reliability_reason.empty()) {
                note += tr("\nПричина: %1")
                            .arg(QString::fromStdString(component.reliability_reason));
            }
            entry->setToolTip(0, note);
        }
    }
    tree_->blockSignals(blocked);
    hint_->setText(groups_.empty()
                       ? tr("Групп нет: выполните совместную подгонку по всей "
                            "кривой.")
                       : tr("Групп: %1. Решение по группе — одна компонента, "
                            "несколько компонент или неоднозначно; причина — "
                            "в подсказке и в подробностях группы.")
                             .arg(static_cast<int>(groups_.size())));
}

int GroupsPanel::selectedGroup() const {
    QTreeWidgetItem* item = tree_->currentItem();
    if (item == nullptr) return -1;
    // Строка компоненты: берём родителя — это группа.
    if (item->parent() != nullptr) item = item->parent();
    for (std::size_t i = 0; i < groups_.size(); ++i) {
        if (item->text(0).toInt() - 1 == static_cast<int>(i)) {
            return static_cast<int>(i);
        }
    }
    return -1;
}

void GroupsPanel::setSelectedGroup(int index) {
    if (index < 0 || index >= static_cast<int>(groups_.size())) {
        tree_->clearSelection();
        return;
    }
    QTreeWidgetItem* item = tree_->topLevelItem(index);
    if (item == nullptr) return;
    const bool blocked = tree_->blockSignals(true);
    tree_->setCurrentItem(item);
    tree_->blockSignals(blocked);
}

int GroupsPanel::groupCount() const { return static_cast<int>(groups_.size()); }

QString GroupsPanel::groupRowText(int index) const {
    if (index < 0 || index >= static_cast<int>(groups_.size())) return QString();
    QTreeWidgetItem* item = tree_->topLevelItem(index);
    if (item == nullptr) return QString();
    QStringList cells;
    for (int column = 0; column < tree_->columnCount(); ++column) {
        cells << item->text(column);
    }
    return cells.join(QStringLiteral(" | "));
}

QString GroupsPanel::decisionReason(int index) const {
    if (index < 0 || index >= static_cast<int>(groups_.size())) return QString();
    return QString::fromStdString(groups_[static_cast<std::size_t>(index)].decision_reason);
}

QString GroupsPanel::selectedSummary() const {
    const int index = selectedGroup();
    if (index < 0 || index >= static_cast<int>(groups_.size())) return QString();
    const ObservedGroupView& group = groups_[static_cast<std::size_t>(index)];
    return tr("Группа %1: 2θ = %2°, %3, компонент: %4")
        .arg(static_cast<int>(group.index) + 1)
        .arg(number(group.two_theta_deg, 3))
        .arg(QString::fromStdString(groupDecisionLabel(group)))
        .arg(static_cast<int>(group.components.size()));
}

void GroupsPanel::onSelectionChanged() {
    emit groupSelected(selectedGroup());
}

void GroupsPanel::onItemActivated(QTreeWidgetItem* item, int column) {
    Q_UNUSED(column)
    if (item == nullptr) return;
    emit groupDetailsRequested(selectedGroup());
}

}  // namespace xrdqt
