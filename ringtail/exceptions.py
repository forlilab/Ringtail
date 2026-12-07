#!/usr/bin/env python
# -*- coding: utf-8 -*-
#
# Ringtail custom exceptions
#


class RingtailError(Exception):
    """Base class for ringtail exceptions"""


class StorageError(RingtailError):
    pass


class MergeError(StorageError):
    pass


class VersionError(StorageError):
    pass


class DatabaseInsertionError(StorageError):
    pass


class DatabaseConnectionError(StorageError):
    pass


class DatabaseQueryError(StorageError):
    pass


class RTCoreError(RingtailError):
    pass


class OptionError(RingtailError):
    pass


class MissingColumnError(OptionError):
    """Requested columns are absent from the current database's queryable schema."""

    def __init__(self, columns):
        if isinstance(columns, str):
            columns = [columns]
        self.columns = tuple(dict.fromkeys(columns))
        names = ", ".join(repr(column) for column in self.columns)
        label = "Column" if len(self.columns) == 1 else "Columns"
        super().__init__(f"{label} {names} not found in any queryable table.")


class FileParsingError(RingtailError):
    pass


class FileParsingErrorAdgpu(FileParsingError):
    pass


class FileParsingErrorPdbqt(FileParsingError):
    pass


class FileParsingErrorSdf(FileParsingError):
    pass


class WriteToStorageError(RingtailError):
    pass


class MultiprocessingError(RingtailError):
    pass


class OutputError(RingtailError):
    pass


class ReceptorError(RingtailError):
    pass
