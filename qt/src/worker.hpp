#pragma once

// Фоновые вычисления окна: тяжёлые операции ядра (оценка кандидатов,
// уточнение) вынесены из потока окна, чтобы интерфейс не замирал.
//
// Модуль даёт три вещи:
//
//   * поток выполнения задачи и канал отчёта о ходе работы (ProgressSink);
//   * отмену задачи по требованию пользователя — отмена кооперативная,
//     задача сама проверяет sink.cancelled() и завершается;
//   * счётчик поколений: каждая запущенная задача получает свой номер,
//     поэтому результат устаревшей задачи можно отбросить, не затирая
//     результат новой.
//
// Поток выполнения задачи не должен трогать виджеты и мост ядра, пока
// задача не закончилась: окно на время работы задачи отключает действия,
// меняющие образец, фон и набор фаз.

#include <QObject>
#include <QString>

#include <atomic>
#include <functional>
#include <mutex>
#include <string>
#include <thread>

namespace xrdqt {

/// Канал отчёта о ходе фоновой задачи.
class ProgressSink {
public:
    virtual ~ProgressSink() = default;
    /// Требуется ли прервать задачу (вызывается из потока задачи).
    virtual bool cancelled() const = 0;
    /// Сообщить о ходе работы: процент выполнения (0…100) и текст.
    virtual void report(int percent, const std::string& message) = 0;
    /// Сообщить об ошибке задачи (необязательный канал).
    ///
    /// Если задача вызовет fail(), сигнал finished() придёт с ok = false
    /// и указанным текстом. По умолчанию ошибка не сообщается.
    virtual void fail(const std::string& message) { (void)message; }
};

/// Исполнитель фоновых задач окна.
class TaskRunner : public QObject {
    Q_OBJECT
public:
    explicit TaskRunner(QObject* parent = nullptr);
    ~TaskRunner() override;

    /// Идёт ли задача прямо сейчас.
    bool busy() const;
    /// Номер поколения последней запущенной задачи (0 — задач не было).
    quint64 generation() const;
    /// Запускает задачу в отдельном потоке.
    ///
    /// Если задача уже выполняется, она отменяется и дожидается выхода:
    /// одновременно с мостом работает только одна задача.
    ///
    /// @param job  тело задачи; получает канал прогресса
    /// @return номер поколения запущенной задачи
    quint64 start(const std::function<void(ProgressSink&)>& job);
    /// Просит текущую задачу завершиться (кооперативно).
    void cancel();

signals:
    /// Ход работы задачи (доставляется в потоке окна).
    void progress(int percent, const QString& message);
    /// Задача закончилась: ok = false, если отменена или завершилась ошибкой.
    void finished(quint64 generation, bool ok, const QString& error);

private:
    class Sink;

    /// Тело потока задачи.
    void run(quint64 generation, const std::function<void(ProgressSink&)>& job);
    /// Передать сообщение о прогрессе в поток окна.
    void postProgress(int percent, const QString& message);

    mutable std::mutex mutex_;
    std::thread worker_;
    std::atomic<bool> cancel_requested_{false};
    std::atomic<bool> busy_{false};
    std::atomic<quint64> generation_{0};
};

}  // namespace xrdqt
