#include "phasotron/io/file_source.hpp"

#include "phasotron/core/error.hpp"
#include "phasotron/io/dada_file.hpp"
#include "phasotron/io/psrfits_search.hpp"

namespace phasotron::io {

std::unique_ptr<Source> open_file_source(const std::string& path) {
    if (PsrfitsSearchSource::probe(path)) {
        return std::unique_ptr<Source>(new PsrfitsSearchSource(path));
    }
    if (DadaFileSource::probe(path)) {
        return std::unique_ptr<Source>(new DadaFileSource(path));
    }
    throw Error(ErrorCode::UnsupportedFormat,
                "cannot read '" + path + "': it is neither PSRFITS search-mode data nor a DADA file");
}

} // namespace phasotron::io
