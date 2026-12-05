/**
 * @file main.cpp
 * @brief Точка входа исполняемого файла xrd-core.
 *
 * Это только инфраструктурная оболочка: она печатает версию ядра и
 * выполняет короткую самопроверку базовых компонентов (JSON и CSV).
 * Научные алгоритмы здесь не реализуются.
 */

#include <iostream>
#include <string>
#include <vector>

#include "xrd/args.hpp"
#include "xrd/cli.hpp"
#include "xrd/csv.hpp"
#include "xrd/json.hpp"
#include "xrd/version.hpp"

namespace {

/// Печатает краткую справку по использованию.
void printUsage() {
    std::cout << "xrd-core " XRDCORE_VERSION_STR " — вычислительное ядро XRD\n"
              << "Использование: xrd-core [опция]\n\n"
              << "  -v, --version   вывести версию ядра\n"
              << "  -h, --help      вывести эту справку\n"
              << "      --self-test выполнить самопроверку JSON и CSV\n\n"
              << "Команды (xrd-core <команда> [опции]):\n"
              << "  profile, background, peaks, metrics\n"
              << "Подробнее: xrd-core help\n";
}

/// Выполняет короткую самопроверку и возвращает число ошибок.
int runSelfTest() {
    int errors = 0;

    xrd::Json parsed = xrd::Json::parse("{\"name\": \"core\", \"version\": 1}");
    if (!parsed.isObject() || !parsed.has("name") ||
        parsed["name"].asString() != "core") {
        std::cout << "самопроверка JSON: ОШИБКА разбора\n";
        ++errors;
    }

    xrd::Json number = xrd::Json::integer(42);
    if (number.dump() != "42") {
        std::cout << "самопроверка JSON: ОШИБКА сериализации числа\n";
        ++errors;
    }

    const std::string csv = "a,b\n1,2\n";
    const std::vector<std::string> header = xrd::readCsvHeader(csv);
    const std::vector<std::vector<std::string>> rows = xrd::readCsvRows(csv);
    if (header.size() != 2 || header[0] != "a" || rows.size() != 1 || rows[0][1] != "2") {
        std::cout << "самопроверка CSV: ОШИБКА разбора\n";
        ++errors;
    }

    if (errors == 0) {
        std::cout << "самопроверка: OK\n";
    }
    return errors;
}

}  // namespace

int main(int argc, char** argv) {
    // Аргументы в UTF-8: на Windows main() получает их в ANSI-кодовой странице,
    // и пути с кириллицей и знаком «°» ломаются.
    std::vector<std::string> utf8 = xrd::utf8Arguments(argc, argv);
    std::vector<char*> pointers = xrd::argumentPointers(utf8);
    const int arg_count = static_cast<int>(utf8.size());
    char** arg_values = pointers.data();

    // Команды вычислительного ядра: profile, background, peaks, metrics.
    if (arg_count >= 2) {
        const std::string command = arg_values[1];
        if (command != "-v" && command != "--version" && command != "-h" &&
            command != "--help" && command != "--self-test") {
            return xrd::runCli(arg_count, arg_values);
        }
    }
    for (int i = 1; i < arg_count; ++i) {
        const std::string arg = arg_values[i];
        if (arg == "-v" || arg == "--version") {
            std::cout << "xrd-core " XRDCORE_VERSION_STR " (номер версии "
                      << XRDCORE_VERSION_INT << ")\n";
            return 0;
        }
        if (arg == "-h" || arg == "--help") {
            printUsage();
            return 0;
        }
        if (arg == "--self-test") {
            return runSelfTest() == 0 ? 0 : 1;
        }
        std::cerr << "Неизвестный аргумент: " << arg << "\n";
        printUsage();
        return 2;
    }

    std::cout << "xrd-core " XRDCORE_VERSION_STR " — инфраструктура вычислительного ядра\n"
              << "Библиотека xrdcore готова к сборке; используйте --self-test.\n";
    return 0;
}
