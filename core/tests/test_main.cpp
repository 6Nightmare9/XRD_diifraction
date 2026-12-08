/**
 * @file test_main.cpp
 * @brief Точка входа тест-раннера xrdcore_tests.
 */

#include "test_main.hpp"
#include "test_paths.hpp"

#include "xrd/args.hpp"

#include <chrono>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#endif

namespace xrdtest {
namespace {

/// Явно заданный каталог тестовых данных (аргумент --testdata=).
std::string g_testDataArgument;

/// Хранилище реестра тестов.
std::vector<TestCase>& registryStorage() {
    static std::vector<TestCase> instance;
    return instance;
}

/// Счётчик провалов текущего теста.
int g_failures = 0;

/// Имя текущего теста.
std::string g_currentTest;

}  // namespace

std::vector<TestCase>& registry() {
    return registryStorage();
}

void addTest(const char* name, const char* file, int line, TestFn fn) {
    registryStorage().push_back(TestCase{std::string(name), std::string(file), line, fn});
}

int& currentFailures() {
    return g_failures;
}

std::string& currentTestName() {
    return g_currentTest;
}

void reportFailure(const char* file, int line, const std::string& message) {
    ++g_failures;
    std::cout << "[ПРОВАЛ] " << g_currentTest << " (" << file << ":" << line
              << "): " << message << std::endl;
}

namespace {

/// Каталог исполняемого файла тестов.
std::filesystem::path executableDirectory() {
#ifdef _WIN32
    wchar_t buffer[MAX_PATH] = {0};
    const DWORD length = GetModuleFileNameW(nullptr, buffer, MAX_PATH);
    if (length > 0) {
        return std::filesystem::path(buffer).parent_path();
    }
#else
    std::error_code code;
    const std::filesystem::path exe = std::filesystem::read_symlink("/proc/self/exe", code);
    if (!code && !exe.empty()) {
        return exe.parent_path();
    }
#endif
    std::error_code fallback_code;
    return std::filesystem::current_path(fallback_code);
}

/// Признак существования каталога без исключений.
bool isDirectory(const std::filesystem::path& path) {
    std::error_code code;
    return std::filesystem::is_directory(path, code);
}

}  // namespace

std::filesystem::path testDataRoot() {
    static std::filesystem::path root;
    static bool resolved = false;
    if (resolved) {
        return root;
    }
    resolved = true;
    // Явно заданный каталог не подменяется запасным: если его нет, тесты
    // должны честно сообщить об этом, а не молча взять другой.
    if (!g_testDataArgument.empty()) {
        root = xrd::pathFromUtf8(g_testDataArgument);
        return root;
    }
    if (const char* env = std::getenv("XRD_TESTDATA")) {
        if (env[0] != 0) {
            root = xrd::pathFromUtf8(env);
            return root;
        }
    }
    const std::filesystem::path exe_dir = executableDirectory();
    const std::filesystem::path candidates[] = {
        exe_dir / "testdata",
        exe_dir / ".." / "testdata",
        exe_dir / ".." / ".." / "testdata",
        std::filesystem::path("testdata"),
    };
    for (const std::filesystem::path& candidate : candidates) {
        if (isDirectory(candidate)) {
            std::error_code code;
            const std::filesystem::path canonical =
                std::filesystem::weakly_canonical(candidate, code);
            root = code ? candidate : canonical;
            return root;
        }
    }
    root = candidates[0];
    return root;
}

std::string expectedDataPath(const std::string& relative) {
    // UTF-8: на Windows .string() вернул бы путь в ANSI-кодовой странице,
    // и в сообщении кириллица превратилась бы в «?».
    return (testDataRoot() / relative).u8string();
}

std::filesystem::path testDataFile(const std::string& relative) {
    const std::filesystem::path candidate = testDataRoot() / relative;
    std::error_code code;
    if (std::filesystem::exists(candidate, code)) {
        return candidate;
    }
    reportFailure(__FILE__, __LINE__,
                  "нет тестового ресурса: ожидался файл " + expectedDataPath(relative));
    return {};
}

std::filesystem::path tempDirectory() {
    static std::filesystem::path directory;
    if (!directory.empty()) {
        return directory;
    }
    std::error_code code;
    std::filesystem::path base = std::filesystem::temp_directory_path(code);
    if (code) {
        base = std::filesystem::current_path(code);
    }
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    for (int attempt = 0; attempt < 1000; ++attempt) {
        const std::filesystem::path candidate =
            base / ("xrdcore_tests_" + std::to_string(stamp) + "_" + std::to_string(attempt));
        if (std::filesystem::create_directory(candidate, code)) {
            directory = candidate;
            break;
        }
    }
    return directory;
}

namespace {

/// Удаляет временный каталог прогона (только то, что создал этот процесс).
void removeTempDirectory() {
    const std::filesystem::path directory = tempDirectory();
    if (directory.empty()) {
        return;
    }
    std::error_code code;
    std::filesystem::remove_all(directory, code);
}

/// Сохраняет аргумент --testdata=<каталог>.
void setTestDataArgument(const std::string& value) {
    g_testDataArgument = value;
}

}  // namespace

}  // namespace xrdtest

int main(int argc, char** argv) {
    // Аргументы в UTF-8: на Windows main() получает их в ANSI-кодовой
    // странице, и путь к каталогу ресурсов с кириллицей или знаком «°»
    // терялся бы ещё до разбора.
    const std::vector<std::string> arguments = xrd::utf8Arguments(argc, argv);
    for (std::size_t i = 1; i < arguments.size(); ++i) {
        const std::string& argument = arguments[i];
        const std::string prefix = "--testdata=";
        if (argument.rfind(prefix, 0) == 0) {
            xrdtest::setTestDataArgument(argument.substr(prefix.size()));
        }
    }
    const std::vector<xrdtest::TestCase>& tests = xrdtest::registry();
    int failedTests = 0;

    std::cout << "=== Тесты xrdcore ===" << std::endl;
    for (const xrdtest::TestCase& test : tests) {
        xrdtest::currentTestName() = test.name;
        xrdtest::currentFailures() = 0;
        try {
            test.fn();
        } catch (const std::exception& error) {
            xrdtest::reportFailure(test.file.c_str(), test.line,
                                   std::string("необработанное исключение: ") + error.what());
        } catch (...) {
            xrdtest::reportFailure(test.file.c_str(), test.line,
                                   "необработанное исключение неизвестного типа");
        }
        if (xrdtest::currentFailures() == 0) {
            std::cout << "[ OK ] " << test.name << std::endl;
        } else {
            ++failedTests;
            std::cout << "[ FAIL ] " << test.name << std::endl;
        }
    }

    xrdtest::removeTempDirectory();

    std::cout << tests.size() << " тестов, " << static_cast<std::size_t>(failedTests)
              << " провалов" << std::endl;
    return failedTests == 0 ? 0 : 1;
}
