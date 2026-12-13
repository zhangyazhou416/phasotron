#include "phasotron/core/buffer.hpp"

#include <cstddef>
#include <cstring>
#include <limits>
#include <new>
#include <utility>

namespace phasotron {

namespace {

constexpr std::align_val_t kAlignment{64};

} // namespace

Buffer::Buffer(Buffer&& other) noexcept : data_(other.data_), bytes_(other.bytes_) {
    other.data_ = nullptr;
    other.bytes_ = 0;
}

Buffer& Buffer::operator=(Buffer&& other) noexcept {
    if (this != &other) {
        ::operator delete(data_, kAlignment);
        data_ = std::exchange(other.data_, nullptr);
        bytes_ = std::exchange(other.bytes_, 0);
    }
    return *this;
}

Buffer::~Buffer() {
    ::operator delete(data_, kAlignment);
}

void Buffer::resize(std::uint64_t bytes) {
    if (bytes == bytes_) {
        return;
    }
    ::operator delete(data_, kAlignment);
    data_ = nullptr;
    bytes_ = 0;
    if (bytes == 0) {
        return;
    }
    if (bytes > std::numeric_limits<std::size_t>::max()) {
        throw Error(ErrorCode::InvalidArgument, "buffer of " + std::to_string(bytes) +
                                                    " bytes does not fit in this process");
    }
    data_ = ::operator new(static_cast<std::size_t>(bytes), kAlignment);
    bytes_ = bytes;
}

void Buffer::clear() noexcept {
    if (data_ != nullptr) {
        std::memset(data_, 0, static_cast<std::size_t>(bytes_));
    }
}

} // namespace phasotron
