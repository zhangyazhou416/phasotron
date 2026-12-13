#pragma once

#include <string>

namespace phasotron::io {

//! A FITS file open for reading, with CFITSIO errors turned into phasotron::Error.
//!
//! The CFITSIO header is not part of this interface: the handle is an implementation detail of
//! the library. A handle is not safe to share between threads; open one per thread.
class FitsFile {
public:
    FitsFile(FitsFile&& other) noexcept;
    FitsFile& operator=(FitsFile&& other) noexcept;
    FitsFile(const FitsFile&) = delete;
    FitsFile& operator=(const FitsFile&) = delete;
    ~FitsFile();

    //! Open an existing file for reading. Throws FileNotFound when it does not exist and
    //! FitsError when it is not a FITS file.
    static FitsFile open(const std::string& path);

    const std::string& path() const noexcept { return path_; }

    //! Go to the first extension named `extension`, or to the primary header. Throws FitsError
    //! when there is no such extension.
    void move_to(const std::string& extension);
    void move_to_primary();

    //! A keyword's value. The first form throws FitsError when the keyword is missing or is not
    //! of that type; the second yields `fallback` instead.
    std::string text(const std::string& keyword) const;
    long long integer(const std::string& keyword) const;
    double real(const std::string& keyword) const;
    std::string text(const std::string& keyword, const char* fallback) const;
    long long integer(const std::string& keyword, long long fallback) const;
    double real(const std::string& keyword, double fallback) const;

    //! Rows of the binary table that is current.
    long rows() const;

    //! Bytes of one row of a fixed-width table column. Throws UnsupportedFormat when the column
    //! holds variable-length arrays, which have no fixed size.
    long column_bytes(int column) const;

    //! Number of the column named `name`, or 0 when the table has no such column.
    int column(const std::string& name) const;

    //! Read `count` bytes of a table column, starting `first_byte` bytes into row `first_row`
    //! and running on into the following rows. Rows and bytes are counted from one.
    void read_bytes(int column, long first_row, long first_byte, long count, unsigned char* out) const;

    //! Read `count` elements of a column from row `first_row` on; a row holds several elements
    //! when the column is a vector.
    void read_floats(int column, long first_row, long count, float* out) const;
    void read_doubles(int column, long first_row, long count, double* out) const;

private:
    FitsFile() = default;

    struct Handle;
    mutable Handle* handle_ = nullptr;  // Reading a keyword only moves scratch state: the status.
    std::string path_;

    std::string read_text(const std::string& keyword, bool& found) const;
    long long read_integer(const std::string& keyword, bool& found) const;
    double read_real(const std::string& keyword, bool& found) const;
};

} // namespace phasotron::io
