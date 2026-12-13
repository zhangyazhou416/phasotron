#include "phasotron/io/fits.hpp"

#include "phasotron/core/error.hpp"

#include <fitsio.h>

#include <cstdio>
#include <cstring>
#include <utility>

namespace phasotron::io {

namespace {

constexpr int kTextWidth = 72;  // FLEN_VALUE: one keyword value with room to spare.

//! Length of a fixed-width string that may not be terminated.
std::size_t length(const char* text) {
    std::size_t size = 0;
    while (size < kTextWidth && text[size] != '\0') {
        ++size;
    }
    return size;
}

//! Drop the blanks FITS pads strings with.
std::string trimmed(const char* value) {
    const std::string raw(value, length(value));
    const std::size_t end = raw.find_last_not_of(' ');
    return end == std::string::npos ? std::string() : raw.substr(0, end + 1);
}

} // namespace

//! The file pointer together with the status that every CFITSIO call carries.
struct FitsFile::Handle {
    fitsfile* file = nullptr;
    int status = 0;
};

FitsFile::FitsFile(FitsFile&& other) noexcept : handle_(other.handle_), path_(std::move(other.path_)) {
    other.handle_ = nullptr;
}

FitsFile& FitsFile::operator=(FitsFile&& other) noexcept {
    if (this != &other) {
        FitsFile discarded(std::move(*this));
        handle_ = other.handle_;
        path_ = std::move(other.path_);
        other.handle_ = nullptr;
    }
    return *this;
}

FitsFile::~FitsFile() {
    if (handle_ == nullptr) {
        return;
    }
    int status = 0;
    fits_close_file(handle_->file, &status);
    delete handle_;
}

FitsFile FitsFile::open(const std::string& path) {
    std::FILE* probe = std::fopen(path.c_str(), "rb");
    if (probe == nullptr) {
        throw Error(ErrorCode::FileNotFound, "fits: cannot open '" + path + "'");
    }
    std::fclose(probe);

    Handle handle;
    fits_open_file(&handle.file, path.c_str(), READONLY, &handle.status);
    if (handle.status != 0) {
        char text[FLEN_ERRMSG] = {0};
        fits_get_errstatus(handle.status, text);
        const int status = handle.status;
        if (handle.file != nullptr) {
            int closing = 0;
            fits_close_file(handle.file, &closing);
        }
        throw Error(ErrorCode::FitsError, "fits: " + path + ": not a readable FITS file: " +
                                              trimmed(text) + " (status " + std::to_string(status) + ")");
    }

    FitsFile opened;
    opened.handle_ = new Handle(handle);
    opened.path_ = path;
    return opened;
}

void FitsFile::move_to(const std::string& extension) {
    // CFITSIO takes the name as a writable buffer.
    char name[kTextWidth] = {0};
    extension.copy(name, kTextWidth - 1);
    fits_movnam_hdu(handle_->file, ANY_HDU, name, 0, &handle_->status);
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": no extension named '" + extension +
                                              "' (status " + std::to_string(status) + ")");
    }
}

void FitsFile::move_to_primary() {
    fits_movabs_hdu(handle_->file, 1, nullptr, &handle_->status);
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": cannot go to the primary header (status " +
                                              std::to_string(status) + ")");
    }
}

std::string FitsFile::read_text(const std::string& keyword, bool& found) const {
    char value[kTextWidth] = {0};
    fits_read_key(handle_->file, TSTRING, keyword.c_str(), value, nullptr, &handle_->status);
    found = handle_->status == 0;
    if (handle_->status == KEY_NO_EXIST) {
        handle_->status = 0;
        return std::string();
    }
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": keyword " + keyword + " is not text (status " +
                                              std::to_string(status) + ")");
    }
    return trimmed(value);
}

long long FitsFile::read_integer(const std::string& keyword, bool& found) const {
    long long value = 0;
    fits_read_key(handle_->file, TLONGLONG, keyword.c_str(), &value, nullptr, &handle_->status);
    found = handle_->status == 0;
    if (handle_->status == KEY_NO_EXIST) {
        handle_->status = 0;
        return 0;
    }
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": keyword " + keyword +
                                              " is not an integer (status " + std::to_string(status) + ")");
    }
    return value;
}

double FitsFile::read_real(const std::string& keyword, bool& found) const {
    double value = 0.0;
    fits_read_key(handle_->file, TDOUBLE, keyword.c_str(), &value, nullptr, &handle_->status);
    found = handle_->status == 0;
    if (handle_->status == KEY_NO_EXIST) {
        handle_->status = 0;
        return 0.0;
    }
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": keyword " + keyword +
                                              " is not a number (status " + std::to_string(status) + ")");
    }
    return value;
}

std::string FitsFile::text(const std::string& keyword) const {
    bool found = false;
    const std::string value = read_text(keyword, found);
    if (!found) {
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": keyword " + keyword + " is missing");
    }
    return value;
}

long long FitsFile::integer(const std::string& keyword) const {
    bool found = false;
    const long long value = read_integer(keyword, found);
    if (!found) {
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": keyword " + keyword + " is missing");
    }
    return value;
}

double FitsFile::real(const std::string& keyword) const {
    bool found = false;
    const double value = read_real(keyword, found);
    if (!found) {
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": keyword " + keyword + " is missing");
    }
    return value;
}

std::string FitsFile::text(const std::string& keyword, const char* fallback) const {
    bool found = false;
    const std::string value = read_text(keyword, found);
    return found ? value : fallback;
}

long long FitsFile::integer(const std::string& keyword, long long fallback) const {
    bool found = false;
    const long long value = read_integer(keyword, found);
    return found ? value : fallback;
}

double FitsFile::real(const std::string& keyword, double fallback) const {
    bool found = false;
    const double value = read_real(keyword, found);
    return found ? value : fallback;
}

long FitsFile::rows() const {
    long rows = 0;
    fits_get_num_rows(handle_->file, &rows, &handle_->status);
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": cannot count table rows (status " +
                                              std::to_string(status) + ")");
    }
    return rows;
}

long FitsFile::column_bytes(int column) const {
    int type = 0;
    long repeat = 0;
    long width = 0;
    fits_get_coltype(handle_->file, column, &type, &repeat, &width, &handle_->status);
    if (handle_->status == 0 && type < 0) {
        // A negative type code marks a variable-length array: one descriptor per row.
        handle_->status = 0;
        throw Error(ErrorCode::UnsupportedFormat, "fits: " + path_ + ": column " + std::to_string(column) +
                                                      " is a variable-length array");
    }
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": cannot size column " +
                                              std::to_string(column) + " (status " + std::to_string(status) + ")");
    }
    return repeat * width;
}

int FitsFile::column(const std::string& name) const {
    char wanted[kTextWidth] = {0};
    name.copy(wanted, kTextWidth - 1);
    int column = 0;
    fits_get_colnum(handle_->file, CASESEN, wanted, &column, &handle_->status);
    if (handle_->status == BAD_COL_NUM) {
        handle_->status = 0;
        return 0;
    }
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": column " + name + " (status " +
                                              std::to_string(status) + ")");
    }
    return column;
}

void FitsFile::read_bytes(int column, long first_row, long first_byte, long count,
                          unsigned char* out) const {
    int any_null = 0;
    fits_read_col_byt(handle_->file, column, first_row, first_byte, count, 0, out, &any_null,
                      &handle_->status);
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": cannot read column " +
                                              std::to_string(column) + " (status " +
                                              std::to_string(status) + ")");
    }
}

void FitsFile::read_floats(int column, long first_row, long count, float* out) const {
    int any_null = 0;
    fits_read_col(handle_->file, TFLOAT, column, first_row, 1, count, nullptr, out, &any_null,
                  &handle_->status);
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": cannot read column " +
                                              std::to_string(column) + " (status " +
                                              std::to_string(status) + ")");
    }
}

void FitsFile::read_doubles(int column, long first_row, long count, double* out) const {
    int any_null = 0;
    fits_read_col(handle_->file, TDOUBLE, column, first_row, 1, count, nullptr, out, &any_null,
                  &handle_->status);
    if (handle_->status != 0) {
        const int status = handle_->status;
        handle_->status = 0;
        throw Error(ErrorCode::FitsError, "fits: " + path_ + ": cannot read column " +
                                              std::to_string(column) + " (status " +
                                              std::to_string(status) + ")");
    }
}

} // namespace phasotron::io
