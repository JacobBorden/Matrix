// Each executable includes exactly one immutable legacy implementation.
#include LEGACY_HEADER
#include <array>
#include <new>
#include <type_traits>
#include <utility>
#include <iostream>
#include <string>
struct Fault { int marker; };
struct Value {
    static int live, constructors, assignments, fail_constructor, fail_assignment;
    // Only intercept element buffers, never the row table or test machinery.
    inline static int attempts = 0, fail_buffer = -1, buffers = 0;
    static void* operator new[](std::size_t bytes) {
        if (++attempts == fail_buffer) throw std::bad_alloc{};
        void* p = ::operator new[](bytes);
        ++buffers;
        return p;
    }
    static void operator delete[](void* p) noexcept {
        --buffers;
        ::operator delete[](p);
    }

    int value=0;
    Value() { if (++constructors==fail_constructor) throw Fault{101}; ++live; }
    Value(const Value& x):value(x.value) { ++live; }
    Value& operator=(const Value& x) {
        if (++assignments==fail_assignment) throw Fault{202};
        value=x.value; return *this;
    }
    ~Value() { --live; }
    static void reset() {
        constructors = assignments = attempts = 0;
        fail_constructor = fail_assignment = fail_buffer = -1;
    }
};
int Value::live=0,Value::constructors=0,Value::assignments=0;
int Value::fail_constructor=-1,Value::fail_assignment=-1;
int passed=0,failed=0;
void check(bool ok,const std::string& s) {
    std::cout<<(ok?"PASS ":"FAIL ")<<s<<'\n';ok?++passed:++failed;
}
using M=Matrix::Matrix<Value>;
int sentinel(size_t r,size_t c) { return int(17+31*r+7*c); }
void fill(M& m,int offset) {
    for(size_t r=0;r<m.rows();++r)for(size_t c=0;c<m.cols();++c)
        m[r][c].value=offset+sentinel(r,c);
}
bool values(const M& m,size_t rows,size_t cols,int offset) {
    if(m.rows()!=rows||m.cols()!=cols||m.size()!=rows*cols)return false;
    for(size_t r=0;r<rows;++r) {
        if(m[r].size()!=cols)return false;
        for(size_t c=0;c<cols;++c)if(m[r][c].value!=offset+sentinel(r,c))return false;
    }
    return true;
}
void one(bool construction,int slot) {
    Value::reset();
    const std::string label=(construction?"constructor ":"assignment ")+std::to_string(slot);
    {
        M source(2,3),dest(3,2);fill(source,0);fill(dest,-200);
        auto* source_address=&source[0][0];
#ifdef NEURO
        auto* dest_address=&dest[0][0];const auto dest_capacity=dest.capacity();
#endif
        const auto source_capacity=source.capacity();
        Value::reset();
        if(construction)Value::fail_constructor=slot;else Value::fail_assignment=slot;
        bool exact=false,wrong=false;
        try { dest=source; }catch(const Fault& e){exact=e.marker==(construction?101:202);}
        catch(...){wrong=true;}
        const int ctor_calls=Value::constructors,assign_calls=Value::assignments;
        Value::reset();
        const int row=(slot-1)/3;
        check(exact&&!wrong,label+" exact_exception");
        check(ctor_calls==(construction?slot:(row+1)*3),label+" constructor_count");
        check(assign_calls==(construction?row*3:slot),label+" assignment_count");
        check(values(source,2,3,0),label+" source_shape_values");
        check(source.capacity()==source_capacity,label+" source_capacity");
        check(&source[0][0]==source_address,label+" source_storage_identity");
#ifdef NEURO
        check(dest.rows()==3&&dest.cols()==2&&dest.size()==6,label+" destination_metadata");
        check(dest.capacity()==dest_capacity,label+" destination_capacity");
        check(values(dest,3,2,-200),label+" destination_values");
        check(&dest[0][0]==dest_address,label+" destination_storage_identity");
        check(Value::live==12,label+" temporary_cleanup_live_balance");
#else
        check(dest.rows()==2&&dest.cols()==3&&dest.size()==6,label+" destination_metadata");
        check(dest.capacity()==source.capacity(),label+" destination_capacity");
        bool sizes=true,observed=true;
        for(int r=0;r<2;++r) {
            sizes=sizes&&dest[r].size()==size_t(r<=row?3:0);
            // Constructor failure leaves the current row size=3 but storage null.
            // Never index it. Only completed rows, or allocated assignment rows, are safe.
            if(r<row||(!construction&&r==row))for(int c=0;c<3;++c) {
                const int expected=(r<row||c<(slot-1)%3)?sentinel(r,c):0;
                observed=observed&&dest[r][c].value==expected;
            }
        }
        check(sizes,label+" partial_destination_row_sizes");
        check(observed,label+" safely_accessible_partial_values");
        check(Value::live==6+3*(row+(construction?0:1)),label+" partial_destination_live_balance");
#endif
        M* returned=&(dest=source);
        check(returned==&dest,label+" retry_returns_destination");
        check(values(dest,2,3,0),label+" retry_shape_values");
        check(&dest[0][0]!=&source[0][0],label+" retry_independent_storage");
        check(Value::live==12,label+" retry_live_balance");
    }
    check(Value::live==0,label+" final_destructor_balance");
}
// Fixture-only strong guarantee. Keep both owners intact until the copy
// succeeds, then transfer the completed rows without another element copy.
M& staged_copy(M& dest, const M& source) {
    static_assert(std::is_nothrow_move_assignable_v<M>);
    if (&dest == &source) return dest;
    M next(source);
    return dest = std::move(next);
}

bool capacities(const M& m, size_t rows, size_t cols) {
    if (m.rows() != rows || m.cols() != cols || m.size() != rows * cols) return false;
#ifdef NEURO
    const size_t row_capacity = cols * sizeof(Value);
    if (m.capacity() != rows * row_capacity) return false;
#else
    const size_t row_capacity = cols;
    if (m.capacity() != rows) return false;
#endif
    for (size_t r = 0; r < rows; ++r) {
        if (m[r].size() != cols || m[r].capacity() != row_capacity) return false;
    }
    return true;
}

// Capture each buffer separately. Neither pin promises contiguous rows.
template<size_t Rows>
struct Storage {
    const Matrix::MatrixRow<Value>* rows;
    std::array<const Value*, Rows> buffers;

    explicit Storage(const M& m) : rows(&m[0]) {
        for (size_t r = 0; r < Rows; ++r) buffers[r] = &m[r][0];
    }

    bool intact(const M& m, size_t cols, int offset) const {
        if (!capacities(m, Rows, cols) || &m[0] != rows) return false;
        for (size_t r = 0; r < Rows; ++r) {
            if (&m[r][0] != buffers[r]) return false;
        }
        return values(m, Rows, cols, offset);
    }
};

void staged_case(bool construction, int slot) {
    const std::string label = std::string("staged ") +
        (construction ? "constructor " : "assignment ") + std::to_string(slot);
    {
        Value::reset();
        M source(2, 3), dest(3, 2);
        fill(source, 0);
        fill(dest, -200);
        const Storage<2> original_source(source);
        const Storage<3> original_dest(dest);

        Value::reset();
        if (construction) Value::fail_constructor = slot;
        else Value::fail_assignment = slot;
        bool exact = false;
        try {
            staged_copy(dest, source);
        } catch (const Fault& e) {
            exact = e.marker == (construction ? 101 : 202);
        }
        const int row = (slot - 1) / 3;
        check(exact, label + " exact_exception");
        check(Value::constructors == (construction ? slot : (row + 1) * 3) &&
              Value::assignments == (construction ? row * 3 : slot), label + " operation_counts");
        Value::reset();
        check(original_source.intact(source, 3, 0), label + " source_unchanged");
        check(original_dest.intact(dest, 2, -200), label + " destination_unchanged");
        check(Value::live == 12, label + " temporary_cleanup");

        M& result = staged_copy(dest, source);
        check(&result == &dest, label + " retry_returns_destination");
        const bool copied = capacities(dest, 2, 3);
        check(copied, label + " retry_shape_and_capacities");
        check(copied && values(dest, 2, 3, 0), label + " retry_values");
        if (copied) fill(dest, -300);
        check(copied && original_source.intact(source, 3, 0), label + " independent_copy");
        check(Value::live == 12, label + " retry_live_balance");
    }
    check(Value::live == 0, label + " final_destructor_balance");
}

#ifndef NEURO
bool partial_bitmap_copy(const M& dest, size_t completed) {
    if (dest.rows() != 2 || dest.cols() != 3 || dest.size() != 6 || dest.capacity() != 2)
        return false;
    for (size_t r = 0; r < 2; ++r) {
        // The failed row has already published its size but has no buffer.
        const size_t expected = r <= completed ? 3 : 0;
        if (dest[r].size() != expected || dest[r].capacity() != expected) return false;
        if (r < completed) {
            for (size_t c = 0; c < 3; ++c)
                if (dest[r][c].value != sentinel(r, c)) return false;
        }
    }
    return true;
}
#endif

void allocation_case(bool staged, int slot) {
    const std::string label = std::string(staged ? "staged" : "direct") +
        " row allocation " + std::to_string(slot);
    {
        Value::reset();
        M source(2, 3), dest(3, 2);
        fill(source, 0);
        fill(dest, -200);
        const Storage<2> original_source(source);
        const Storage<3> original_dest(dest);
        auto assign = [&]() -> M& {
            return staged ? staged_copy(dest, source) : (dest = source);
        };

        Value::reset();
        Value::fail_buffer = slot;
        bool propagated = false;
        try {
            assign();
        } catch (const std::bad_alloc&) {
            propagated = true;
        }
        const int completed = slot - 1;
        check(propagated, label + " bad_alloc");
        check(Value::attempts == slot, label + " allocation_site");
        check(Value::constructors == 3 * completed && Value::assignments == 3 * completed,
              label + " completed_element_operations");
        Value::reset();
        check(original_source.intact(source, 3, 0), label + " source_unchanged");

#ifndef NEURO
        if (!staged) {
            check(partial_bitmap_copy(dest, completed), label + " partial_destination");
            check(Value::buffers == 2 + completed, label + " partial_buffers");
            check(Value::live == 6 + 3 * completed, label + " partial_elements");
        } else
#endif
        {
            check(original_dest.intact(dest, 2, -200), label + " destination_unchanged");
            check(Value::buffers == 5, label + " temporary_buffers_released");
            check(Value::live == 12, label + " temporary_elements_destroyed");
        }

        M& result = assign();
        check(&result == &dest, label + " retry_returns_destination");
        const bool copied = capacities(dest, 2, 3) && values(dest, 2, 3, 0);
        check(copied, label + " retry_shape_capacity_values");
        if (copied) fill(dest, -300);
        check(copied && original_source.intact(source, 3, 0), label + " independent_copy");
        check(Value::buffers == 4 && Value::live == 12, label + " retry_balance");
    }
    check(Value::buffers == 0 && Value::live == 0, label + " final_balance");
}

void self_assignment(bool staged) {
    const std::string label = staged ? "staged self " : "self ";
    Value::reset();
    {
        M m(2, 3);
        fill(m, 0);
        const Storage<2> original(m);
        Value::reset();
        Value::fail_constructor = Value::fail_assignment = 1;
        M* result = nullptr;
        try {
            result = staged ? &staged_copy(m, m) : &(m = m);
        } catch (...) {
            // A throwing assignment cannot have returned the destination.
        }
        check(result == &m, label + "return_no_exception");
        check(Value::constructors == 0 && Value::assignments == 0, label + "no_element_operations");
        Value::reset();
        check(original.intact(m, 3, 0), label + "state_preserved");
        check(Value::live == 6, label + "live_balance");
    }
    check(Value::live == 0, label + "final_destructor_balance");
}

int main() {
    for(int i=1;i<=6;++i)one(true,i);
    for(int i=1;i<=6;++i)one(false,i);
    self_assignment(false);
    for (int slot = 1; slot <= 6; ++slot) {
        staged_case(true, slot);
        staged_case(false, slot);
    }
    self_assignment(true);
    for (int slot = 1; slot <= 2; ++slot) {
        allocation_case(false, slot);
        allocation_case(true, slot);
    }
    std::cout<<"RESULT passed="<<passed<<" failed="<<failed<<'\n';return failed?1:0;
}
