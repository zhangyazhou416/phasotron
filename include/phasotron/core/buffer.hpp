#pragma once

#include "phasotron/core/signal.hpp"

#include <cstdint>

namespace phasotron {

//! Owning, 64-byte-aligned host memory. Movable, never copied.
class Buffer {
public:
    Buffer() = default;
    Buffer(const Buffer&) = delete;
    Buffer& operator=(const Buffer&) = delete;
    Buffer(Buffer&& other) noexcept;
    Buffer& operator=(Buffer&& other) noexcept;
    ~Buffer();

    //! Reallocate to `bytes`; the previous contents are lost. A zero size frees the memory.
    void resize(std::uint64_t bytes);

    //! Set every byte to zero.
    void clear() noexcept;

    void* data() const noexcept { return data_; }
    std::uint64_t bytes() const noexcept { return bytes_; }
    BufferRef ref() const noexcept { return BufferRef{data_, bytes_, Space::Host}; }

private:
    void* data_ = nullptr;
    std::uint64_t bytes_ = 0;
};

} // namespace phasotron
