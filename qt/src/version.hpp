// Версия приложения xrdtoolkit (нативное окно на Qt5).
//
// Значение задаётся системой сборки: CMake берёт его из
// project(xrdtoolkit_qt VERSION ...) и передаёт макросом XRD_APP_VERSION.
// Если окно собирается без CMake, работает значение по умолчанию.
//
// Версия окна совпадает с версией пакета Python (xrdtoolkit.__version__)
// и с версией в имени архива поставки.
#ifndef XRD_QT_VERSION_HPP
#define XRD_QT_VERSION_HPP

#ifndef XRD_APP_VERSION
#define XRD_APP_VERSION "2.1.0"
#endif

#endif  // XRD_QT_VERSION_HPP
