"""Эталон чтения файлов STOE .mdi (вынесен из пакета xrdtoolkit).

Модули каталога:
    * mdi_reference.py — эталонный читатель .mdi (Python);
    * make_mdi.py — генератор синтетических .mdi и JSON-эталона;
    * test_mdi.py — тесты pytest, фиксирующие поведение читателя.

Спецификация формата — mdi_format.md.
"""

from .mdi_reference import (  # noqa: F401
    FORMAT_NAME,
    TAIL_MARKER_TEXT,
    WAVELENGTH_SOURCE_HEADER,
    MdiError,
    MdiProfile,
    parse_mdi,
    read_mdi,
)

__all__ = [
    "FORMAT_NAME",
    "MdiError",
    "MdiProfile",
    "TAIL_MARKER_TEXT",
    "WAVELENGTH_SOURCE_HEADER",
    "parse_mdi",
    "read_mdi",
]
