// What the CFITSIO writers of the I/O layer share: a file handle and the translation of errors.
#pragma once

#include "phasotron/core/error.hpp"

#include <fitsio.h>

#include <string>

namespace phasotron::io::internal {

//! A CFITSIO file open for writing, with the status that every call carries. Closing the file
//! is all the destructor does: whether the file was completed is reported before, by its writer.
struct FitsWriter {
    fitsfile* file = nullptr;
    int status = 0;
    std::string path;   // Named in every error.

    FitsWriter() = default;
    FitsWriter(const FitsWriter&) = delete;
    FitsWriter& operator=(const FitsWriter&) = delete;
    ~FitsWriter() {
        if (file != nullptr) {
            int ignored = 0;
            fits_close_file(file, &ignored);
        }
    }
};

//! Throw FitsError when a call on `writer` has failed, naming what the calls were doing.
inline void check(FitsWriter& writer, const std::string& what) {
    if (writer.status == 0) {
        return;
    }
    char text[FLEN_ERRMSG] = {0};
    fits_get_errstatus(writer.status, text);
    const int status = writer.status;
    writer.status = 0;
    throw Error(ErrorCode::FitsError,
                "psrfits: " + writer.path + ": " + what + ": " + text + " (status " + std::to_string(status) + ")");
}

//! The keywords of the header that is current.
struct Keywords {
    FitsWriter& writer;

    void text(const char* name, const std::string& value, const char* comment) const {
        fits_write_key(writer.file, TSTRING, name, const_cast<char*>(value.c_str()), comment, &writer.status);
        check(writer, std::string("cannot write ") + name);
    }
    void flag(const char* name, bool value, const char* comment) const {
        int stored = value ? 1 : 0;
        fits_write_key(writer.file, TLOGICAL, name, &stored, comment, &writer.status);
        check(writer, std::string("cannot write ") + name);
    }
    void real(const char* name, double value, const char* comment) const {
        fits_write_key(writer.file, TDOUBLE, name, &value, comment, &writer.status);
        check(writer, std::string("cannot write ") + name);
    }
    //! Integers go in as the widest type; the card is the same whatever their size.
    void integer(const char* name, long long value, const char* comment) const {
        fits_write_key(writer.file, TLONGLONG, name, &value, comment, &writer.status);
        check(writer, std::string("cannot write ") + name);
    }
};

//! Write the `count` values of one type to `column` of table row `row`; rows and columns are
//! counted from one, and a table grows to hold the row.
template <typename T>
void write_column(FitsWriter& writer, int type, int column, long row, const T* values, std::size_t count) {
    fits_write_col(writer.file, type, column, row, 1, static_cast<LONGLONG>(count),
                   const_cast<T*>(values), &writer.status);
    check(writer, "cannot write column " + std::to_string(column) + " of row " + std::to_string(row));
}

//! Write one string of table row `row`, cut to the `width` characters the column holds.
inline void write_text(FitsWriter& writer, int column, long row, const std::string& value, std::size_t width) {
    const std::string fit = value.substr(0, width);
    char* text = const_cast<char*>(fit.c_str());
    fits_write_col(writer.file, TSTRING, column, row, 1, 1, &text, &writer.status);
    check(writer, "cannot write column " + std::to_string(column) + " of row " + std::to_string(row));
}

} // namespace phasotron::io::internal
