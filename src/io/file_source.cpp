#include "phasotron/io/file_source.hpp"

#include "phasotron/core/error.hpp"
#include "phasotron/io/dada_file.hpp"
#include "phasotron/io/psrfits_search.hpp"
#include "phasotron/io/sigproc_file.hpp"

namespace phasotron::io {

std::unique_ptr<Source> open_file_source(const std::string& path) {
    if (PsrfitsSearchSource::probe(path)) {
        return std::unique_ptr<Source>(new PsrfitsSearchSource(path));
    }
    if (DadaFileSource::probe(path)) {
        return std::unique_ptr<Source>(new DadaFileSource(path));
    }
    if (SigProcSource::probe(path)) {
        return std::unique_ptr<Source>(new SigProcSource(path));
    }
    throw Error(ErrorCode::UnsupportedFormat,
                "cannot read '" + path + "': it is neither PSRFITS search-mode data, a DADA file nor a SIGPROC file");
}

} // namespace phasotron::io
