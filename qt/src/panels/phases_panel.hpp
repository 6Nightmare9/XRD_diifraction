#pragma once

// Панель фаз: свойства активных фаз и добавление следующей фазы в уточнение.
//
// Панель ничего не вычисляет сама: она показывает свойства активных фаз,
// посчитанные ядром (xrd::ranking::phaseProperties), и просит окно добавить
// выбранную фазу-кандидата в уточнение. После добавления окно уточняет
// активный набор совместно и заново оценивает оставшихся кандидатов —
// поэтому список кандидатов в панели обновляется после каждой такой операции.

#include <QObject>
#include <QString>
#include <QWidget>

#include <string>
#include <vector>

#include "xrd/engine.hpp"
#include "xrd/ranking.hpp"

class QComboBox;
class QLabel;
class QPushButton;
class QTreeWidget;
class QTreeWidgetItem;

namespace xrdqt {

/// Панель фаз активного набора.
class PhasesPanel : public QWidget {
    Q_OBJECT
public:
    explicit PhasesPanel(QWidget* parent = nullptr);

    /// Показывает свойства активных фаз.
    void setPhases(const std::vector<xrd::PhaseProperties>& phases);
    /// Показывает кандидатов, доступных для добавления в уточнение.
    void setCandidates(const std::vector<std::string>& candidate_ids);
    /// Идентификатор выбранного кандидата (пусто — ничего не выбрано).
    std::string selectedCandidate() const;
    /// Блокирует действия на время фоновой задачи.
    void setBusy(bool busy);

signals:
    /// Пользователь просит добавить выбранную фазу в уточнение.
    ///
    /// Окно запускает фоновую задачу: совместное уточнение активного набора
    /// и повторную оценку оставшихся кандидатов.
    void phaseAddRequested(const QString& phase_id);

    /// Пользователь просит снять выбранную активную фазу.
    ///
    /// Окно запускает фоновую задачу: оставшиеся фазы уточняются совместно,
    /// а кандидаты оцениваются заново — список пересчитывается.
    void phaseRemoveRequested(const QString& phase_id);

    /// Выбрана активная фаза — окно показывает её свойства.
    void phaseSelected(const QString& phase_id);

private slots:
    void onAddClicked();
    void onRemoveClicked();

private:
    /// Свойства фаз, показанные в таблице (нужно для подробностей).
    std::vector<xrd::PhaseProperties> phases_;
    QTreeWidget* table_ = nullptr;
    QComboBox* candidates_ = nullptr;
    QPushButton* add_button_ = nullptr;
    QPushButton* remove_button_ = nullptr;
    QLabel* hint_ = nullptr;
};

}  // namespace xrdqt
