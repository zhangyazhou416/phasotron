#pragma once

#include "phasotron/io/source.hpp"

#include <memory>
#include <string>

namespace phasotron::io {

//! The source that reads the file at `path`, chosen by what the file is: PSRFITS search-mode
//! data or a DADA file. Throws UnsupportedFormat when it is neither.
std::unique_ptr<Source> open_file_source(const std::string& path);

} // namespace phasotron::io
