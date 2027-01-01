// Exactly one immutable legacy definition per executable.
#include LEGACY_HEADER
#include <iostream>
#include <new>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
// Value[] uses its own allocation pair below. During these single-threaded
// operations the only remaining array new-expressions allocate MatrixRow[].
// Count net changes too: a successful resize replaces one existing table.
struct TableProbe {
    inline static thread_local TableProbe* active = nullptr;
    int fail_at, attempts = 0, balance = 0;

    explicit TableProbe(int site) : fail_at(site) { active = this; }
    ~TableProbe() { active = nullptr; }
    TableProbe(const TableProbe&) = delete;
    TableProbe& operator=(const TableProbe&) = delete;
};

void* operator new[](std::size_t bytes) {
    auto* probe = TableProbe::active;
    if (probe && ++probe->attempts == probe->fail_at) throw std::bad_alloc{};
    void* p = ::operator new(bytes);
    if (probe) ++probe->balance;
    return p;
}
void operator delete[](void* p) noexcept {
    if (p && TableProbe::active) --TableProbe::active->balance;
    ::operator delete(p);
}
void operator delete[](void* p, std::size_t) noexcept {
    ::operator delete[](p);
}

struct Fault { int marker; };
struct Value {
    static int live, constructors, assignments, fail_constructor, fail_assignment;
    // Only intercept element buffers, never the row table or test machinery.
    inline static int attempts = 0, fail_buffer = -1, buffers = 0;
    static void* operator new[](std::size_t bytes) {
        if (++attempts == fail_buffer) throw std::bad_alloc{};
        void* p = ::operator new(bytes);
        ++buffers;
        return p;
    }
    static void operator delete[](void* p) noexcept {
        --buffers;
        ::operator delete(p);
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
// The scheduled populated cases start at 2x3. The operation schedules are independent of the pins.
struct Target {
    size_t rows, cols;
    const char* label;
};
constexpr Target growth{3, 5, "growth "};
constexpr Target shrink{1, 2, "shrink "};
constexpr Target equal_size{2, 3, "equal "};
enum class Op { table, buffer, constructor, assignment };
struct Event {
    Op op;
    int row, buffers, ctors, assigns;
    int table = 0;

    std::string label() const {
        if (op == Op::table) return "table allocation " + std::to_string(table);
        if (op == Op::buffer) return "row allocation " + std::to_string(buffers);
        if (op == Op::constructor) return "constructor " + std::to_string(ctors);
        return "assignment " + std::to_string(assigns);
    }

    template<class Resize>
    bool inject(Resize resize) const {
        Value::reset();
        if (op == Op::buffer) Value::fail_buffer = buffers;
        if (op == Op::constructor) Value::fail_constructor = ctors;
        if (op == Op::assignment) Value::fail_assignment = assigns;
        try {
            resize();
        } catch (const std::bad_alloc&) {
            if (op == Op::table)
                return TableProbe::active->attempts == table && Value::attempts == buffers;
            return op == Op::buffer && Value::attempts == buffers;
        } catch (const Fault& e) {
            return (op == Op::constructor && e.marker == 101) ||
                   (op == Op::assignment && e.marker == 202);
        }
        return false;
    }
};

std::vector<Event> schedule(Target target, bool staged) {
    std::vector<Event> events;
    int buffers = 0, ctors = 0, assigns = 0;
    auto row_buffer = [&](int row, int constructions, int assignments) {
        events.push_back({Op::buffer, row, ++buffers, ctors, assigns});
        for (int i = 0; i < constructions; ++i)
            events.push_back({Op::constructor, row, buffers, ++ctors, assigns});
        for (int i = 0; i < assignments; ++i)
            events.push_back({Op::assignment, row, buffers, ctors, ++assigns});
    };
    if (target.rows == equal_size.rows) {
#ifndef NEURO
        // Bitmap rebuilds both moved rows even when the width matches.
        if (!staged) {
            row_buffer(0, 3, 3);
            row_buffer(1, 3, 3);
        }
#endif
        return events;
    }
    if (staged) {
        row_buffer(0, 3, 3);
        row_buffer(1, 3, 3);
    }
    if (target.rows == shrink.rows) {
        // Only row 0 is moved, then shortened. Row 1 is never resized.
        row_buffer(0, 2, 2);
        return events;
    }
#ifdef NEURO
    row_buffer(0, 5, 3);
    row_buffer(1, 5, 3);
    row_buffer(2, 5, 0);
#else
    // Bitmap initializes the third row with five elements and one fill temporary.
    row_buffer(2, 6, 5);
    row_buffer(0, 5, 3);
    row_buffer(1, 5, 3);
    row_buffer(2, 5, 5); // Even equal-size rows are reallocated.
#endif
    return events;
}

bool has_shape(M& matrix, size_t rows, size_t cols);

void direct_case(Target target, const Event& event, int expected_buffers) {
    Value::reset();
    const std::string label = std::string(target.label) + "direct " + event.label();
    {
        M matrix(2,3);
        for(size_t r=0;r<2;++r)for(size_t c=0;c<3;++c)matrix[r][c].value=sentinel(r,c);
        auto* second_row_address=&matrix[1][0];const auto capacity=matrix.capacity();
        const bool exact = event.inject([&] { matrix.resize(target.rows, target.cols); });
        check(exact, label + " exact_exception");
        check(Value::constructors == event.ctors, label + " exact_constructor_count");
        check(Value::assignments == event.assigns, label + " exact_assignment_count");
        Value::reset();
        check(matrix.rows()==2&&matrix.cols()==3&&matrix.size()==6,label+" unchanged_matrix_metadata");
        check(matrix.capacity()==capacity,label+" unchanged_matrix_capacity");
#ifdef NEURO
        const bool survives=event.row==0;
#else
        // Bitmap moves all retained rows up front, but leaves discarded
        // rows in the original table until the new table commits.
        const bool survives = target.rows == shrink.rows;
#endif
        check(matrix[0].size()==0&&matrix[0].capacity()==0,label+" first_row_moved_out");
        check(matrix[1].size()==size_t(survives?3:0),label+" second_row_size");
        check(matrix[1].capacity()==size_t(survives?
#ifdef NEURO
            3*sizeof(Value)
#else
            3
#endif
            :0),label+" second_row_capacity");
        bool values=true,identity=true;
        // Never index moved-out rows or rely on the stale matrix column count.
        if(survives) {
            if(matrix[1].size()!=3) { values=false;identity=false; }
            else {
                for(size_t c=0;c<3;++c)values=values&&matrix[1][c].value==sentinel(1,c);
                identity=&matrix[1][0]==second_row_address;
            }
        }
        check(values,label+" safely_observable_surviving_values");
        check(identity,label+" surviving_storage_identity");
        check(Value::live==(survives?3:0),label+" temporary_and_moved_storage_destroyed");
        check(Value::buffers == (survives ? 1 : 0), label + " surviving_buffers");
        matrix.resize(target.rows, target.cols);
        const bool shape = has_shape(matrix, target.rows, target.cols);
        bool retry_values = shape;
        for (size_t r = 0; shape && r < target.rows; ++r) {
            for (size_t c = 0; c < target.cols; ++c) {
                // A surviving row 1 is discarded on a successful shrink.
                const int expected = survives && r == 1 && c < 3 ? sentinel(r,c) : 0;
                retry_values = retry_values && matrix[r][c].value == expected;
            }
        }
        check(shape, label + " retry_restores_consistent_shape");
        check(retry_values, label + " retry_preserves_only_surviving_values");
        check(Value::live == int(target.rows * target.cols), label + " retry_live_balance");
        check(Value::attempts == expected_buffers, label + " retry_allocation_count");
        check(Value::buffers == int(target.rows), label + " retry_buffers");
    }
    check(Value::buffers == 0, label + " final_buffer_balance");
    check(Value::live==0,label+" final_destructor_balance");
}
// Fixture-only candidate for the strong exception guarantee. The original
// stays untouched until all potentially throwing operations have finished.
void staged_resize(M& matrix, size_t rows, size_t cols) {
    static_assert(std::is_nothrow_move_assignable_v<M>);
    // Neither pin needs to copy discarded elements. Let the pin choose
    // the empty shape and allocate any required table before mutation.
    if (!rows || !cols) {
        matrix.resize(rows, cols);
        return;
    }
    // Matrix dimensions can outlive the contents of moved-out rows.
    // Skip staging only for an already rectangular, nonempty matrix.
    if (matrix.rows() == rows && matrix.cols() == cols) {
        size_t r = 0;
        while (r < rows && matrix[r].size() == cols) ++r;
        if (r == rows) return;
    }
    M next(matrix);
    next.resize(rows, cols);
    matrix = std::move(next);
}

bool has_shape(M& matrix, size_t rows, size_t cols) {
#ifdef NEURO
    const size_t capacity = rows * cols * sizeof(Value);
    const size_t row_capacity = cols * sizeof(Value);
#else
    const size_t capacity = rows;
    const size_t row_capacity = cols;
#endif
    if (matrix.rows() != rows || matrix.cols() != cols ||
        matrix.size() != rows * cols || matrix.capacity() != capacity) return false;
    for (size_t r = 0; r < rows; ++r) {
        if (matrix[r].size() != cols || matrix[r].capacity() != row_capacity) return false;
    }
    return true;
}

bool has_values(M& matrix) {
    for (size_t r = 0; r < matrix.rows(); ++r) {
        for (size_t c = 0; c < matrix.cols(); ++c) {
            const int expected = r < 2 && c < 3 ? sentinel(r, c) : 0;
            if (matrix[r][c].value != expected) return false;
        }
    }
    return true;
}

// Table allocation precedes any row moves, even on the direct path.
void preservation_case(Target target, const Event& event, int expected_buffers, bool staged) {
    const std::string label = std::string(target.label) + (staged ? "staged " : "direct ") + event.label();
    {
        M matrix(2, 3);
        for (size_t r = 0; r < 2; ++r)
            for (size_t c = 0; c < 3; ++c) matrix[r][c].value = sentinel(r, c);
        auto* rows = &matrix[0];
        auto* first = &matrix[0][0];
        auto* second = &matrix[1][0];

        auto resize = [&] {
            if (staged) staged_resize(matrix, target.rows, target.cols);
            else matrix.resize(target.rows, target.cols);
        };
        bool exact;
        int table_balance;
        {
            TableProbe probe(event.table);
            exact = event.inject(resize);
            table_balance = probe.balance;
        }
        if (event.op == Op::table)
            check(table_balance == 0, label + " temporary_tables_released");
        check(exact, label + " exact_exception");
        check(Value::constructors == event.ctors && Value::assignments == event.assigns,
              label + " exact_operation_counts");
        Value::reset();

        const bool intact = has_shape(matrix, 2, 3);
        check(intact, label + " original_shape_and_capacities");
        check(intact && &matrix[0] == rows, label + " original_row_array");
        check(intact && &matrix[0][0] == first && &matrix[1][0] == second,
              label + " original_element_storage");
        check(intact && has_values(matrix), label + " original_values");
        check(Value::live == 6, label + " temporary_cleanup");

        check(Value::buffers == 2, label + " original_buffers_only");
        int table_attempts;
        {
            TableProbe probe(0);
            if (intact) resize();
            table_attempts = probe.attempts;
            table_balance = probe.balance;
        }
        if (event.op == Op::table) {
            check(table_attempts == (staged ? 2 : 1), label + " retry_table_count");
            check(table_balance == 0, label + " retry_table_replaced");
        }
        const bool resized = intact && has_shape(matrix, target.rows, target.cols);
        check(resized, label + " retry_shape_and_capacities");
        check(resized && has_values(matrix), label + " retry_prefix_and_defaults");
        check(Value::live == int(target.rows * target.cols), label + " retry_live_balance");
        check(Value::attempts == expected_buffers, label + " retry_allocation_count");
        check(Value::buffers == int(target.rows), label + " retry_buffers");
    }
    check(Value::buffers == 0, label + " final_buffer_balance");
    check(Value::live == 0, label + " final_destructor_balance");
}

void exercise_equal_size() {
    const Event first_table{Op::table, -1, 0, 0, 0, 1};
    const auto direct = schedule(equal_size, false);
    const int buffers = direct.empty() ? 0 : direct.back().buffers;
    preservation_case(equal_size, first_table, buffers, false);
    for (const auto& event : direct) direct_case(equal_size, event, buffers);

    const std::string label = "equal staged ";
    {
        M matrix(2, 3);
        for (size_t r = 0; r < 2; ++r)
            for (size_t c = 0; c < 3; ++c) matrix[r][c].value = sentinel(r, c);
        auto* rows = &matrix[0];
        auto* first = &matrix[0][0];
        auto* second = &matrix[1][0];
        Value::reset();
        Value::fail_buffer = Value::fail_constructor = Value::fail_assignment = 1;
        bool completed = true;
        int tables, balance;
        {
            TableProbe probe(1);
            try {
                staged_resize(matrix, 2, 3);
            } catch (const std::bad_alloc&) {
                completed = false;
            } catch (const Fault&) {
                completed = false;
            }
            tables = probe.attempts;
            balance = probe.balance;
        }
        check(completed, label + "no_exception");
        check(tables == 0 && balance == 0, label + "no_table_operations");
        check(Value::attempts == 0 && Value::buffers == 2, label + "no_buffer_operations");
        check(Value::constructors == 0 && Value::assignments == 0 && Value::live == 6,
              label + "no_default_construction_or_assignment");
        Value::reset();
        const bool intact = has_shape(matrix, 2, 3);
        check(intact && has_values(matrix), label + "shape_capacities_and_values");
        check(intact && &matrix[0] == rows, label + "original_row_array");
        check(intact && &matrix[0][0] == first && &matrix[1][0] == second,
              label + "original_element_storage");

        // A short last row must defeat a metadata-only fast path.
        if (intact) matrix[1].resize(2);
        check(intact && matrix.rows() == 2 && matrix.cols() == 3 && matrix[1].size() == 2,
              label + "short_row_precondition");
        if (intact) staged_resize(matrix, 2, 3);
        const bool restored = intact && has_shape(matrix, 2, 3);
        check(restored, label + "short_row_restored");
        bool values = restored;
        for (size_t r = 0; restored && r < 2; ++r)
            for (size_t c = 0; c < 3; ++c)
                values = values && matrix[r][c].value == (r == 1 && c == 2 ? 0 : sentinel(r, c));
        check(values, label + "short_row_prefix_and_default");
    }
    check(Value::buffers == 0 && Value::live == 0, label + "final_balance");
}

bool default_2x3(M& matrix) {
    if (!has_shape(matrix, 2, 3)) return false;
    for (size_t r = 0; r < 2; ++r)
        for (size_t c = 0; c < 3; ++c)
            if (matrix[r][c].value != 0) return false;
    return true;
}

// Empty targets discard every element. Only Bitmap's positive row count
// can require a table, and that allocation precedes all row moves.
void empty_case(Target target, bool staged) {
    const std::string label = std::string(target.label) + (staged ? "adapter " : "direct ");
#ifdef NEURO
    constexpr size_t rows = 0, cols = 0;
#else
    const size_t rows = target.rows, cols = target.cols;
#endif
    {
        M matrix(2, 3);
        for (size_t r = 0; r < 2; ++r)
            for (size_t c = 0; c < 3; ++c) matrix[r][c].value = sentinel(r, c);

        // Arm all element faults even on the successful path. An accidental
        // staging copy must not silently add a new failure point.
        auto attempt = [&](bool fail_table) {
            Value::reset();
            Value::fail_buffer = Value::fail_constructor = Value::fail_assignment = 1;
            bool bad_alloc = false, element_fault = false;
            int tables, balance;
            {
                TableProbe probe(fail_table ? 1 : 0);
                try {
                    if (staged) staged_resize(matrix, target.rows, target.cols);
                    else matrix.resize(target.rows, target.cols);
                } catch (const std::bad_alloc&) {
                    bad_alloc = true;
                } catch (const Fault&) {
                    element_fault = true;
                }
                tables = probe.attempts;
                balance = probe.balance;
            }
            const auto phase = label + (fail_table ? "fault " : "clear ");
            check(!element_fault && bad_alloc == fail_table, phase + "exception");
            check(tables == (rows ? 1 : 0), phase + "table_attempts");
            check(balance == (fail_table || rows ? 0 : -1), phase + "table_balance");
            check(Value::attempts == 0 && Value::constructors == 0 && Value::assignments == 0,
                  phase + "no_element_operations");
            Value::reset();
        };

        if (rows) {
            auto* table = &matrix[0];
            auto* first = &matrix[0][0];
            auto* second = &matrix[1][0];
            attempt(true);
            const bool intact = has_shape(matrix, 2, 3);
            check(intact && has_values(matrix), label + "fault_shape_capacities_and_values");
            check(intact && &matrix[0] == table && &matrix[0][0] == first && &matrix[1][0] == second,
                  label + "fault_original_storage");
            check(Value::live == 6 && Value::buffers == 2, label + "fault_lifetime");
        }
        attempt(false);
        const bool empty = has_shape(matrix, rows, cols);
        check(empty, label + "empty_shape_and_capacities");
        check(Value::live == 0 && Value::buffers == 0, label + "discarded_all_elements");

        if (empty) matrix.resize(2, 3);
        const bool defaults = empty && default_2x3(matrix);
        check(defaults, label + "regrowth_all_defaults");
        check(Value::live == 6 && Value::buffers == 2, label + "regrowth_lifetime");
    }
    check(Value::live == 0 && Value::buffers == 0, label + "final_balance");
}

// Explicit zero-length rows can own storage even though no Value is live.
void zero_width_case(const Event& event, bool staged) {
    const auto label = std::string("2x0 to 2x3 ") + (staged ? "staged " : "direct ") + event.label();
    {
        M matrix(2, 0);
        for (size_t r = 0; r < 2; ++r) matrix[r] = Matrix::MatrixRow<Value>(0);
        auto* table = &matrix[0];
        // Inspect the iterator pointers without dereferencing an empty row.
        auto buffer = [&](size_t r) { return matrix[r].begin().operator->(); };
        auto* first = buffer(0);
        auto* second = buffer(1);
#ifdef NEURO
        constexpr int original = 2;
#else
        constexpr int original = 0;
#endif
        check(has_shape(matrix, 2, 0) && Value::live == 0 && Value::buffers == original &&
              (first != nullptr) == (original != 0) && (second != nullptr) == (original != 0),
              label + " starting_storage");

        auto resize = [&] {
            if (staged) staged_resize(matrix, 2, 3);
            else matrix.resize(2, 3);
        };
        const int tables = staged ? 2 : 1;
        bool exact;
        int attempts, balance;
        {
            TableProbe probe(event.table);
            exact = event.inject(resize);
            attempts = probe.attempts;
            balance = probe.balance;
        }
        check(exact, label + " exact_exception");
        check(Value::attempts == event.buffers && Value::constructors == event.ctors &&
              Value::assignments == 0, label + " operation_counts");
        check(attempts == (event.table ? event.table : tables) && balance == 0,
              label + " table_unwind");
        Value::reset();

        const bool intact = has_shape(matrix, 2, 0) && &matrix[0] == table;
        check(intact, label + " original_table_and_shape");
        // Direct Neuro moves each row before its buffer allocation. Never
        // compare a saved pointer once its allocation has been released.
        const int moved = (staged || event.op == Op::table) ? 0 : event.row + 1;
        const int retained = original ? original - moved : 0;
        check(intact && Value::buffers == retained &&
              buffer(0) == (moved >= 1 ? nullptr : first) &&
              buffer(1) == (moved >= 2 ? nullptr : second), label + " surviving_storage");
        check(Value::live == 0 && Value::buffers == retained, label + " fault_lifetime");

        {
            TableProbe probe(0);
            if (intact) resize();
            attempts = probe.attempts;
            balance = probe.balance;
        }
        check(attempts == tables && balance == 0, label + " retry_tables");
        check(Value::attempts == 2 && Value::constructors == 6 && Value::assignments == 0,
              label + " retry_operation_counts");
        const bool defaults = intact && default_2x3(matrix);
        check(defaults, label + " retry_shape_and_defaults");
        check(Value::live == 6 && Value::buffers == 2, label + " retry_lifetime");
    }
    check(Value::live == 0 && Value::buffers == 0, label + " final_balance");
}

void exercise_zero_width() {
    for (bool staged : {false, true}) {
        zero_width_case({Op::table, -1, 0, 0, 0, 1}, staged);
        if (staged) zero_width_case({Op::table, -1, 0, 0, 0, 2}, true);
        for (int row = 0; row < 2; ++row) {
            zero_width_case({Op::buffer, row, row + 1, 3 * row, 0}, staged);
            for (int i = 1; i <= 3; ++i)
                zero_width_case({Op::constructor, row, row + 1, 3 * row + i, 0}, staged);
        }
    }
}

void exercise(Target target) {
    const auto direct = schedule(target, false);
    const auto staged = schedule(target, true);
    for (const auto& event : direct) direct_case(target, event, direct.back().buffers);
    for (const auto& event : staged) preservation_case(target, event, staged.back().buffers, true);
    // Staged resize reaches the second table after copying both original rows.
    const Event first_table{Op::table, -1, 0, 0, 0, 1};
    const Event second_table{Op::table, -1, 2, 6, 6, 2};
    preservation_case(target, first_table, direct.back().buffers, false);
    preservation_case(target, first_table, staged.back().buffers, true);
    preservation_case(target, second_table, staged.back().buffers, true);
}

int main() {
    exercise(growth);
    exercise(shrink);
    exercise_equal_size();
    exercise_zero_width();
    for (Target target : {Target{0, 0, "0x0 "}, Target{0, 3, "0x3 "},
                          Target{2, 0, "2x0 "}, Target{3, 0, "3x0 "}}) {
        empty_case(target, false);
        empty_case(target, true);
    }
    check(Value::live==0,"all_cases_destroyed");
    std::cout<<"RESULT passed="<<passed<<" failed="<<failed<<'\n';return failed?1:0;
}
