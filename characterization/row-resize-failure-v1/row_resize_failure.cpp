// Exactly one immutable legacy definition per executable.
#include LEGACY_HEADER
#include <iostream>
#include <new>
#include <string>
struct Fault { int marker; };
struct Value {
    static int live, constructors, assignments, fail_constructor, fail_assignment;
    // Count only row storage. Allocations for labels and diagnostics are unrelated.
    inline static int attempts = 0, buffers = 0, releases = 0;
    inline static bool fail_buffer = false;
    // Keep the hook distinct so GCC pairs cleanup on constructor failure
    // with this class allocator instead of its inlined global allocation.
    [[gnu::noinline]] static void* operator new[](std::size_t bytes) {
        ++attempts;
        if (fail_buffer) throw std::bad_alloc{};
        void* p = ::operator new[](bytes);
        ++buffers;
        return p;
    }
    static void operator delete[](void* p) noexcept {
        ++releases;
        --buffers;
        ::operator delete[](p);
    }

    int value=0;
    Value() {
        if (++constructors==fail_constructor) throw Fault{101};
        ++live;
    }
    Value(const Value& other):value(other.value) { ++live; }
    Value& operator=(const Value& other) {
        if (++assignments==fail_assignment) throw Fault{202};
        value=other.value; return *this;
    }
    ~Value() { --live; }
    static void reset() {
        constructors = assignments = attempts = releases = 0;
        fail_constructor = fail_assignment = -1;
        fail_buffer = false;
    }
};
int Value::live=0,Value::constructors=0,Value::assignments=0;
int Value::fail_constructor=-1,Value::fail_assignment=-1;
int passed=0,failed=0;
void check(bool ok,const std::string& label) {
    std::cout<<(ok?"PASS ":"FAIL ")<<label<<'\n'; ok?++passed:++failed;
}
using Row=Matrix::MatrixRow<Value>;
bool original(const Row& row) {
    return row.size()==3 && row[0].value==17 && row[1].value==-31 && row[2].value==59;
}
void one(size_t target,bool construction,int slot) {
    Value::reset();
    const std::string label=std::to_string(target)+(construction?" construction ":" assignment ")+std::to_string(slot);
    {
        Row row(3); row[0].value=17;row[1].value=-31;row[2].value=59;
        auto* address=&row[0];const auto capacity=row.capacity();const int live=Value::live;
        Value::reset();
        if(construction)Value::fail_constructor=slot;else Value::fail_assignment=slot;
        bool exact=false,wrong=false;
        try { row.resize(target); } catch(const Fault& e) { exact=e.marker==(construction?101:202); }
        catch(...) { wrong=true; }
        const int calls=construction?Value::constructors:Value::assignments;
        Value::reset();
        check(exact&&!wrong,label+" exact_exception");
        check(calls==slot,label+" injection_reached");
        check(original(row),label+" original_shape_values");
        check(row.capacity()==capacity,label+" original_capacity");
        check(&row[0]==address,label+" original_storage_identity");
        check(Value::live==live,label+" temporary_elements_destroyed");
        row.resize(target);
        bool values=row.size()==target;
        const int expected[]={17,-31,59};
        for(size_t i=0;i<target;++i)values=values&&row[i].value==(i<3?expected[i]:0);
        check(values,label+" retry_succeeds_values");
        check(Value::live==int(target),label+" retry_live_balance");
    }
    check(Value::live==0,label+" final_destructor_balance");
}
void allocation_failure(size_t target) {
    const std::string label = "buffer resize 3 to " + std::to_string(target) + " ";
#ifdef NEURO
    const bool allocates = target != 3;
    const size_t expected_capacity = target * sizeof(Value);
#else
    const bool allocates = true;
    const size_t expected_capacity = target;
#endif
    {
        Value::reset();
        Row row(3);
        row[0].value = 17;
        row[1].value = -31;
        row[2].value = 59;
        auto* address = &row[0];
        const auto capacity = row.capacity();

        Value::reset();
        Value::fail_buffer = true;
        bool bad_alloc = false, unexpected = false;
        try {
            row.resize(target);
        } catch (const std::bad_alloc&) {
            bad_alloc = true;
        } catch (...) {
            unexpected = true;
        }
        Value::fail_buffer = false;
        check(!unexpected && bad_alloc == allocates, label + "exception_outcome");
        check(Value::attempts == int(allocates), label + "allocation_attempts");
        check(Value::constructors == 0 && Value::assignments == 0, label + "no_element_work");
        check(original(row), label + "original_shape_values");
        check(row.capacity() == capacity, label + "original_capacity");
        check(Value::releases == 0 && row.size() == 3 && &row[0] == address,
              label + "original_storage_identity");
        check(Value::buffers == 1 && Value::live == 3, label + "original_balance");

        Value::reset();
        row.resize(target);
        check(Value::attempts == int(allocates) && Value::releases == int(allocates),
              label + "retry_buffer_turnover");
        const int expected[] = {17, -31, 59};
        bool values = row.size() == target;
        for (size_t i = 0; values && i < target; ++i)
            values = row[i].value == (i < 3 ? expected[i] : 0);
        check(values, label + "retry_shape_values");
        check(row.capacity() == expected_capacity, label + "retry_capacity");
        check(Value::buffers == 1 && Value::live == int(target), label + "retry_balance");
    }
    check(Value::buffers == 0 && Value::live == 0, label + "final_balance");
}

int main() {
    // Grow: five constructor sites and three assignment sites.
    // Shrink: two constructor sites and two assignment sites.
    for(int i=1;i<=5;++i)one(5,true,i);
    for(int i=1;i<=3;++i)one(5,false,i);
    for(int i=1;i<=2;++i)one(2,true,i);
    for(int i=1;i<=2;++i)one(2,false,i);
    allocation_failure(5);
    allocation_failure(2);
    allocation_failure(3);
    check(Value::live == 0 && Value::buffers == 0, "all_cases_destroyed");
    std::cout<<"RESULT passed="<<passed<<" failed="<<failed<<'\n';return failed?1:0;
}
