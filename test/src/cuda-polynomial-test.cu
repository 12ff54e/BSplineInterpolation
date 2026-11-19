#include <bsintp/cuda/Polynomial.cuh>

#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace {
using namespace intp::cuda;
using Status = EvaluationStatus;

void require(bool ok, const char* what) {
    if (!ok) { throw std::runtime_error(what); }
}
void near(double actual, double expected, double tolerance, const char* what) {
    if (!(std::abs(actual - expected) <=
          tolerance * (1 + std::abs(expected)))) {
        std::ostringstream error;
        error.precision(17);
        error << what << ": got " << actual << ", expected " << expected;
        throw std::runtime_error(error.str());
    }
}

class Stream {
   public:
    Stream() {
        detail::check_cuda(cudaStreamCreateWithFlags(&s, cudaStreamNonBlocking),
                           "create test stream");
    }
    ~Stream() { cudaStreamDestroy(s); }
    operator cudaStream_t() const { return s; }
    void sync() const {
        detail::check_cuda(cudaStreamSynchronize(s), "complete test stream");
    }
    Stream(const Stream&) = delete;

   private:
    cudaStream_t s{};
};
template <typename T>
struct Managed {
    explicit Managed(std::size_t n) {
        detail::check_cuda(cudaMallocManaged(&p, sizeof(T) * n),
                           "allocate test array");
    }
    ~Managed() { cudaFree(p); }
    Managed(const Managed&) = delete;
    T* p{};
};

template <typename View, typename U, typename T>
__global__ void checked(View v,
                        const U* x,
                        const std::size_t* orders,
                        T* out,
                        Status* status) {
    status[0] = v.value_at(x, out[0]);
    status[1] = v.derivative_at(x, orders, out[1]);
}

void uploaded_bilinear() {
    using Owner = DevicePolynomial<double, 2, 1, float>;
    using Spline = Owner::spline_type;
    const auto field = [](double x, double y) {
        return 5 + 2 * x + 3 * y + 4 * x * y;
    };
    Spline::ControlPointContainer controls(3, 2);
    const std::array<float, 5> xk{{0, 0, 1, 3, 3}};
    const std::array<float, 4> yk{{-3, -3, 2, 2}};
    for (std::size_t i = 0; i < 3; ++i) {
        controls(i, 0) = field(xk[i + 1], -3);
        controls(i, 1) = field(xk[i + 1], 2);
    }
    Spline spline(std::move(controls), intp::util::get_range(xk),
                  intp::util::get_range(yk));
    spline.generate_polynomial_form();
    spline.release_control_points();

    Stream stream;
    Managed<float> coords(10);
    Managed<std::size_t> orders(10);
    Managed<double> values(5), derivatives(5);
    Managed<Status> status(2);
    const float test[10] = {0, -3, 1, -2, 3, 2, -.75f, -4, .125f, .5f};
    std::copy(test, test + 10, coords.p);
    const std::size_t test_orders[10] = {0, 0, 1, 0, 0, 1, 1, 1, 2, 0};
    std::copy(test_orders, test_orders + 10, orders.p);
    Owner snapshot;
    snapshot.upload_async(spline, stream);
    Owner owner(std::move(snapshot));
    bool rejected = false;
    try {
        (void)snapshot.view();
    } catch (const std::logic_error&) { rejected = true; }
    require(rejected, "moved-from owner");
    auto v = owner.view();
    static_assert(std::is_trivially_copyable<decltype(v)>::value,
                  "borrowed view must be trivially copyable");

    detail::check_cuda(evaluate_batch(v, coords.p, values.p, 5, stream),
                       "batch upload values");
    detail::check_cuda(
        derivative_batch(v, coords.p, orders.p, derivatives.p, 5, stream),
        "batch upload derivatives");
    stream.sync();
    for (int i = 0; i < 5; ++i) {
        near(values.p[i], field(test[2 * i], test[2 * i + 1]), 1e-6,
             "uploaded value");
    }
    near(derivatives.p[0], field(0, -3), 1e-6, "zero derivative");
    near(derivatives.p[1], 2 + 4 * (-2), 1e-6, "x derivative");
    near(derivatives.p[2], 3 + 4 * 3, 1e-6, "terminal y derivative");
    near(derivatives.p[3], 4, 1e-6, "mixed derivative during extrapolation");
    near(derivatives.p[4], 0, 0, "above-degree derivative");

    for (int i = 0; i < 3; ++i) {
        coords.p[0] = 1;
        coords.p[1] = i == 0   ? 2
                      : i == 1 ? -4
                               : std::numeric_limits<float>::quiet_NaN();
        orders.p[0] = 2;
        values.p[0] = values.p[1] = 19;
        checked<<<1, 1, 0, stream>>>(v, coords.p, orders.p, values.p, status.p);
        detail::check_cuda(cudaGetLastError(), "launch checked evaluation");
        stream.sync();
        const Status expected = i == 0   ? Status::success
                                : i == 1 ? Status::out_of_range
                                         : Status::nonfinite_coordinate;
        require(status.p[0] == expected && status.p[1] == expected,
                "checked status before above-degree zero");
        near(values.p[0], i == 0 ? field(1, 2) : 19, 1e-6,
             "checked value preserves output on error");
        near(values.p[1], i == 0 ? 0 : 19, 0,
             "checked derivative preserves output on error");
    }

    Spline empty;
    rejected = false;
    try {
        owner.upload(empty);
    } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected && owner.view().coefficients == v.coefficients,
            "failed replacement preserves valid upload");
    Owner synchronous(spline);
    require(synchronous.view().axes[1].stride == 4,
            "coefficient element stride");
    require(
        evaluate_batch(v, nullptr, nullptr, 0) == cudaSuccess &&
            derivative_batch(v, nullptr, nullptr, nullptr, 0) == cudaSuccess &&
            derivative_batch(v, coords.p, nullptr, values.p, 1) ==
                cudaErrorInvalidValue,
        "polynomial batch arguments");
}
}  // namespace

int main() {
    try {
        int device_count = 0;
        const auto status = cudaGetDeviceCount(&device_count);
        if (status == cudaErrorNoDevice ||
            status == cudaErrorInsufficientDriver ||
            (status == cudaSuccess && !device_count)) {
            return 77;
        }
        intp::cuda::detail::check_cuda(status, "count CUDA devices");
        uploaded_bilinear();
        std::cout << "CUDA polynomial tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
