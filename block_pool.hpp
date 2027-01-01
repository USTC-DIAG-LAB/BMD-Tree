#pragma once
#include <cstddef>
#include <memory>
#include <new>
#include <type_traits>
#include <vector>

// Nodes are individually linked, so relocation during container growth is
// unsafe. Slabs stay put. Recycle nodes retired by SPLIT/MERGE before
// obtaining another slab. The solver currently owns one tree per process.
template<class T>
class BlockPool {
    static_assert(std::is_trivially_destructible_v<T>);
    struct Free { Free *next; };
    static_assert(sizeof(T) >= sizeof(Free) && alignof(T) >= alignof(Free));
    struct alignas(T) Slot { std::byte space[sizeof(T)]; };
    static constexpr size_t capacity = 8192;
    std::vector<std::unique_ptr<Slot[]>> slabs;
    size_t cursor = capacity;
    Free *head = nullptr;
public:
    void *acquire() {
        if (head) {
            auto *p = head;
            head = p->next;
            return p;
        }
        if (cursor == capacity) {
            slabs.emplace_back(std::unique_ptr<Slot[]>(new Slot[capacity]));
            cursor = 0;
        }
        return slabs.back()[cursor++].space;
    }
    void release(void *p) noexcept {
        if (p) head = ::new (p) Free{head};
    }
};
