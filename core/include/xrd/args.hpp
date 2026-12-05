#pragma once

// Аргументы командной строки и пути файлов в UTF-8.
//
// На Windows main(argc, argv) получает аргументы в ANSI-кодовой странице, а
// std::filesystem::path из узкой строки трактует её как ANSI. Поэтому пути с
// кириллицей и знаком «°» ломаются: файл не находится, а в отчёт попадают
// испорченные байты. Здесь собраны две вещи:
//   * utf8Arguments() — аргументы командной строки в UTF-8 (через
//     GetCommandLineW и CommandLineToArgvW);
//   * pathFromUtf8() — путь файла из строки UTF-8 (через UTF-16).
// На остальных платформах обе функции возвращают исходные строки.

#include <filesystem>
#include <string>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#include <shellapi.h>
#endif

namespace xrd {

/// Аргументы командной строки в UTF-8.
inline std::vector<std::string> utf8Arguments(int argc, char** argv) {
#ifdef _WIN32
  int count = 0;
  LPWSTR* wide = CommandLineToArgvW(GetCommandLineW(), &count);
  if (wide == nullptr) {
    std::vector<std::string> fallback;
    for (int i = 0; i < argc; ++i) fallback.emplace_back(argv[i]);
    return fallback;
  }
  std::vector<std::string> args;
  args.reserve(static_cast<std::size_t>(count));
  for (int i = 0; i < count; ++i) {
    const int size = WideCharToMultiByte(CP_UTF8, 0, wide[i], -1, nullptr, 0, nullptr, nullptr);
    if (size <= 1) {
      args.emplace_back();
      continue;
    }
    std::string converted(static_cast<std::size_t>(size), '\0');
    WideCharToMultiByte(CP_UTF8, 0, wide[i], -1, converted.data(), size, nullptr, nullptr);
    converted.resize(static_cast<std::size_t>(size - 1));
    args.push_back(converted);
  }
  LocalFree(wide);
  return args;
#else
  std::vector<std::string> args;
  args.reserve(static_cast<std::size_t>(argc));
  for (int i = 0; i < argc; ++i) args.emplace_back(argv[i]);
  return args;
#endif
}

/// Массив указателей на строки аргументов — совместим с сигнатурой main.
inline std::vector<char*> argumentPointers(std::vector<std::string>& args) {
  std::vector<char*> pointers;
  pointers.reserve(args.size() + 1);
  for (std::string& arg : args) pointers.push_back(arg.data());
  pointers.push_back(nullptr);
  return pointers;
}

/// Путь файла из строки UTF-8: на Windows — через UTF-16.
inline std::filesystem::path pathFromUtf8(const std::string& text) {
#ifdef _WIN32
  if (text.empty()) return std::filesystem::path();
  const int size = MultiByteToWideChar(CP_UTF8, 0, text.c_str(), -1, nullptr, 0);
  if (size <= 1) return std::filesystem::path(text);
  std::wstring wide(static_cast<std::size_t>(size), L'\0');
  MultiByteToWideChar(CP_UTF8, 0, text.c_str(), -1, wide.data(), size);
  wide.resize(static_cast<std::size_t>(size - 1));
  return std::filesystem::path(wide);
#else
  return std::filesystem::path(text);
#endif
}

/// Существующий путь файла: сначала UTF-16 (Windows), затем исходная строка.
///
/// Нужен для случаев, когда путь пришёл не в UTF-8, а в ANSI-кодировке
/// (например, аргумент командной строки под Wine или путь из старого
/// конфигурационного файла): тогда UTF-16-трактовка не совпадёт с именем
/// файла, и сработает запасной вариант.
inline std::filesystem::path existingPath(const std::string& text) {
  std::error_code code;
  const std::filesystem::path primary = pathFromUtf8(text);
  if (std::filesystem::exists(primary, code)) return primary;
  const std::filesystem::path fallback(text);
  if (std::filesystem::exists(fallback, code)) return fallback;
  return primary;
}

}  // namespace xrd
