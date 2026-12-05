#include "worker.hpp"

#include <QMetaObject>

#include <exception>
#include <string>

namespace xrdqt {

namespace {
/// Текст задачи, прерванной по требованию пользователя.
const char* const kCancelledMessage = "задача отменена";
/// Текст ошибки, когда причина неизвестна.
const char* const kUnknownMessage = "неизвестная ошибка в задаче";
}  // namespace

// --- Канал прогресса ---------------------------------------------------------

class TaskRunner::Sink final : public ProgressSink {
public:
    Sink(TaskRunner& owner, quint64 generation)
        : owner_(owner), generation_(generation) {}

    bool cancelled() const override { return owner_.cancel_requested_.load(); }

    void report(int percent, const std::string& message) override {
        int value = percent;
        if (value < 0) value = 0;
        if (value > 100) value = 100;
        owner_.postProgress(value, QString::fromStdString(message));
    }

    void fail(const std::string& message) override {
        const std::lock_guard<std::mutex> lock(error_mutex_);
        if (error_.empty()) error_ = message;
    }

    std::string error() const {
        const std::lock_guard<std::mutex> lock(error_mutex_);
        return error_;
    }

private:
    TaskRunner& owner_;
    quint64 generation_;
    mutable std::mutex error_mutex_;
    std::string error_;
};

// --- Исполнитель -------------------------------------------------------------

TaskRunner::TaskRunner(QObject* parent) : QObject(parent) {}

TaskRunner::~TaskRunner() {
    cancel_requested_.store(true);
    if (worker_.joinable()) worker_.join();
}

bool TaskRunner::busy() const { return busy_.load(); }

quint64 TaskRunner::generation() const { return generation_.load(); }

void TaskRunner::cancel() { cancel_requested_.store(true); }

quint64 TaskRunner::start(const std::function<void(ProgressSink&)>& job) {
    const std::lock_guard<std::mutex> lock(mutex_);
    if (worker_.joinable()) {
        // Предыдущая задача прерывается и дожидается выхода: с мостом
        // одновременно работает только одна задача.
        cancel_requested_.store(true);
        worker_.join();
    }
    cancel_requested_.store(false);
    const quint64 generation = generation_.fetch_add(1) + 1;
    busy_.store(true);
    worker_ = std::thread([this, generation, job]() { run(generation, job); });
    return generation;
}

void TaskRunner::postProgress(int percent, const QString& message) {
    QMetaObject::invokeMethod(
        this,
        [this, percent, message]() { emit progress(percent, message); },
        Qt::QueuedConnection);
}

void TaskRunner::run(quint64 generation, const std::function<void(ProgressSink&)>& job) {
    Sink sink(*this, generation);
    bool ok = true;
    std::string error;
    try {
        job(sink);
    } catch (const std::exception& ex) {
        ok = false;
        error = ex.what();
    } catch (...) {
        ok = false;
        error = kUnknownMessage;
    }
    if (sink.cancelled()) {
        ok = false;
        if (error.empty()) error = kCancelledMessage;
    }
    const std::string reported = sink.error();
    if (!reported.empty()) {
        ok = false;
        error = reported;
    }
    busy_.store(false);
    const bool success = ok;
    const std::string message = error;
    QMetaObject::invokeMethod(
        this,
        [this, generation, success, message]() {
            emit finished(generation, success, QString::fromStdString(message));
        },
        Qt::QueuedConnection);
}

}  // namespace xrdqt
