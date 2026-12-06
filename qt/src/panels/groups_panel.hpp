#pragma once

// Панель наблюдаемых групп: что измерено, чем это описано и почему
// принято именно такое решение.
//
// Панель ничего не считает: она показывает группы, собранные слоем
// отображения (qt/src/group_view.hpp) из результатов ядра. По каждой группе
// видно решение (одна компонента / несколько компонент / неоднозначно),
// признак надёжности и причину решения.

#include <QObject>
#include <QString>
#include <QWidget>

#include <vector>

#include "group_view.hpp"

class QLabel;
class QTreeWidget;
class QTreeWidgetItem;

namespace xrdqt {

/// Панель наблюдаемых групп.
class GroupsPanel : public QWidget {
    Q_OBJECT
public:
    explicit GroupsPanel(QWidget* parent = nullptr);

    /// Показывает группы (пустой список — групп нет).
    void setGroups(const std::vector<ObservedGroupView>& groups);
    /// Индекс выделенной группы (-1 — не выделена).
    int selectedGroup() const;
    /// Выделяет группу по индексу.
    void setSelectedGroup(int index);
    /// Число показанных групп.
    int groupCount() const;
    /// Подпись выбранной группы (для строки состояния).
    QString selectedSummary() const;
    /// Текст строки группы по столбцам (для строки состояния и проверок).
    QString groupRowText(int index) const;
    /// Причина решения по группе (пусто — группы нет или причина не задана).
    QString decisionReason(int index) const;

signals:
    /// Выбрана группа (индекс в списке групп).
    void groupSelected(int index);
    /// Запрошены подробности группы (двойной щелчок).
    void groupDetailsRequested(int index);

private slots:
    void onSelectionChanged();
    void onItemActivated(QTreeWidgetItem* item, int column);

private:
    std::vector<ObservedGroupView> groups_;
    QTreeWidget* tree_ = nullptr;
    QLabel* hint_ = nullptr;
};

}  // namespace xrdqt
