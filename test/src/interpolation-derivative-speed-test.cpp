#include "Timer.h"
#include "bench.h"
#include "bsintp/Interpolation.hpp"

#include <algorithm>  // sort
#include <format>
#include <iomanip>  // setw
#include <iostream>
#include <random>
#include <vector>

// M_PI is not part of the standard
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

constexpr std::size_t min_len_power = 12;
constexpr std::size_t max_len_power = 18;

constexpr std::size_t eval_count_power = 16;
constexpr std::size_t eval_count = 1 << eval_count_power;

using spline_orders =
    std::make_index_sequence<6>;  // interpolation orders vary from 0 to 5
using dimensions = std::index_sequence<1, 2, 3>;

template <std::size_t dim>
auto generate_coordinates() {
    std::mt19937 rand_gen(std::random_device{}());
    std::uniform_real_distribution<> uni(-M_PI, M_PI);

    std::vector<std::array<double, dim>> eval_coords;
    eval_coords.reserve(eval_count);
    for (std::size_t i = 0; i < eval_count; ++i) {
        eval_coords.push_back({});
        for (std::size_t j = 0; j < dim; ++j) {
            eval_coords.back()[j] = uni(rand_gen);
        }
    }
    return eval_coords;
}

auto sort_coord(auto coords) {
    constexpr std::size_t dim =
        std::tuple_size<typename decltype(coords)::value_type>::value;
    constexpr double dt_min = 2. * M_PI / (1 << (max_len_power / dim));

    std::sort(coords.begin(), coords.end(), [](auto c0, auto c1) {
        auto to_linear = []<std::size_t... idx>(std::index_sequence<idx...>,
                                                auto coord) {
            return (... +
                    (static_cast<std::size_t>((coord[idx] + M_PI) / dt_min)
                     << ((dim - idx - 1) * max_len_power / dim)));
        };
        auto i0 = to_linear(std::make_index_sequence<dim>{}, c0);
        auto i1 = to_linear(std::make_index_sequence<dim>{}, c1);
        return i0 < i1;
    });
    return coords;
}

int main() {
    using namespace intp;
    auto& timer = Timer::get_timer();

    // random sample points

    auto test_nDx = [&]<std::size_t... dim>(std::index_sequence<dim...>,
                                            auto order, auto point_nums) {
        constexpr auto dimension = sizeof...(dim);
        std::array<double, dimension> dt{(2 * M_PI / point_nums[dim])...};

        const static auto eval_coord = generate_coordinates<dimension>();
        const static auto eval_coord_sorted = sort_coord(eval_coord);

        auto& timer = Timer::get_timer();
        timer.reset();

        constexpr auto mesh_name = "Mesh";
        timer.start(mesh_name);

        auto pn = point_nums;
#ifndef INTP_PERIODIC_NO_DUMMY_POINT
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            pn[i] =
                pn[i] + ((i + 1) % 2);  // 0th, 2nd, ... dimension is periodic
        }
#endif
        Mesh<double, dimension> mesh(pn);
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            auto index = mesh.dimension().dimwise_indices(i);
            mesh(index) =
                (... *
                 std::cos(static_cast<double>(index[dim]) * dt[dim] - M_PI));
        }

        constexpr auto interp_name = "Interpolation";
        timer.pause_and_start(interp_name);

        InterpolationFunction<double, dimension, order> interpND(
            {(dim % 2 == 0)...}, mesh, (dim, std::make_pair(-M_PI, M_PI))...);

        std::array<std::string, dimension> eval_rand_name;
        std::array<std::string, dimension> eval_seq_name;
        for (std::size_t i = 0; i < dimension; ++i) {
            eval_rand_name[i] = std::format("Derivative {} (Random)", i);
            eval_seq_name[i] = std::format("Derivative {} (Sequential)", i);
        }

        std::array<double, dimension> diff{};
        for (std::size_t i = 0; i < dimension; ++i) {
            std::array<std::size_t, dimension> deri_order{};
            deri_order[i] = 1;

            timer.pause_and_start(eval_rand_name[i]);
            for (auto& x : eval_coord) {
                diff[i] += interpND.derivative(x, deri_order);
            }

            timer.pause_and_start(eval_seq_name[i]);
            for (auto& x : eval_coord_sorted) {
                diff[i] -= interpND.derivative(x, deri_order);
            }
        }
        do_not_optimize(diff);

        timer.pause();

        std::cout << "\r\033[2K" << dimension << "D mesh(" << mesh.size()
                  << "), order " << order.value << " complete..." << std::flush;
#ifdef INTP_DEBUG
        INTP_LOG_DEBUG_LAZY([&](std::ostream& out) {
            out << "Evaluate " << eval_coord.size()
                << " times, unsorted and sorted. The differences are";
            for (const auto value : diff) { out << ' ' << value; }
            out << " (floating-point error if nonzero).";
        });

        timer.print();
        std::cout << '\n';
#endif

        std::vector result{timer.get_duration(mesh_name),
                           timer.get_duration(interp_name)};
        for (std::size_t i = 0; i < dimension; ++i) {
            result.push_back(timer.get_duration(eval_rand_name[i]));
            result.push_back(timer.get_duration(eval_seq_name[i]));
        }

        return result;
    };

    using namespace std::chrono;

    auto time_consumptions = ([&]<auto... dim>(std::index_sequence<dim...>) {
        auto func = [&]<auto... idx>(std::index_sequence<idx...> dim_seq,
                                     auto order, auto p) {
            return ([&]<auto... repeat_idx>(
                        std::index_sequence<repeat_idx...>) {
                return ((repeat_idx,
                         test_nDx(dim_seq, order,
                                  std::array<std::size_t, sizeof...(idx)>{
                                      1u << ((p + idx) / sizeof...(idx))...})),
                        ...);
            })(std::make_index_sequence<3>{});
            // repeat 3 times, only return the result of the last one, previous
            // runs are used as warm up.
        };
        return std::array{([&]<auto d>(std::integral_constant<std::size_t, d>) {
            return ([&]<auto... order>(std::index_sequence<order...>) {
                std::vector<
                    std::array<std::vector<high_resolution_clock::duration>,
                               sizeof...(order)>>
                    time_consumption;
                // 2^p = point number
                for (std::size_t p = min_len_power; p <= max_len_power; ++p) {
                    // expand order
                    time_consumption.push_back({func(
                        std::make_index_sequence<d>{},
                        std::integral_constant<std::size_t, order>{}, p)...});
                }
                return time_consumption;
            })(spline_orders{});
        })(std::integral_constant<std::size_t, dim>{})...};
    })(dimensions{});

    constexpr std::size_t col_width_1 = 8;

    auto print_table_head = [](std::size_t col_width_2) {
        const auto col_width_2s = spline_orders::size() * col_width_2;
        std::cout << std::left << '+';
        for (std::size_t i = 0; i < col_width_1 - 1; ++i) { std::cout << '-'; }
        std::cout << '+';
        for (std::size_t i = 0; i < col_width_2s - 1; ++i) { std::cout << '-'; }
        std::cout << "+\n";
        std::cout << "|mesh   |" << std::setw(col_width_2s - 1) << std::left
                  << "spline order" << "|\n";
        std::cout << "|point  ";
        for (std::size_t i = 0; i < spline_orders::size(); ++i) {
            std::cout << '+';
            for (std::size_t j = 0; j < col_width_2 - 1; ++j) {
                std::cout.put('-');
            }
        }
        std::cout << "+\n|number |";
        for (std::size_t i = 0; i < spline_orders::size(); ++i) {
            std::cout << std::setw(col_width_2 - 1) << i << '|';
        }
        std::cout << "\n+";
        for (std::size_t i = 0; i < col_width_1 - 1; ++i) { std::cout << '-'; }
        for (std::size_t i = 0; i < spline_orders::size(); ++i) {
            std::cout << '+';
            for (std::size_t j = 0; j < col_width_2 - 1; ++j) {
                std::cout.put('-');
            }
        }
        std::cout << "+\n";
    };
    auto print_table_foot = [](std::size_t col_width_2) {
        std::cout << std::left << '+';
        for (std::size_t i = 0; i < col_width_1 - 1; ++i) { std::cout << '-'; }
        for (std::size_t i = 0; i < spline_orders::size(); ++i) {
            std::cout << '+';
            for (std::size_t j = 0; j < col_width_2 - 1; ++j) {
                std::cout.put('-');
            }
        }
        std::cout << "+\n";
    };

    const auto default_precision = std::cout.precision();
    std::cout << std::fixed << std::setprecision(2);
    std::size_t dim = 1;
    for (auto& dimensional_result : time_consumptions) {
        std::cout << std::format(
            "\n{}D mesh construction and interpolation from template time "
            "consumption(ms)\n",
            dim);
        // table head
        constexpr std::size_t col_width_interp_time = 16;
        print_table_head(col_width_interp_time);
        auto p = min_len_power;
        for (auto& row : dimensional_result) {
            std::cout << "|2^" << std::setw(col_width_1 - 3) << std::left
                      << p++;
            for (auto& ts : row) {
                std::cout
                    << "|" << std::setw(col_width_interp_time / 2 - 1)
                    << std::right
                    << duration<double, milliseconds::period>(ts[0]).count()
                    << ',' << std::setw((col_width_interp_time - 1) / 2)
                    << std::right
                    << duration<double, milliseconds::period>(ts[1]).count();
            }
            std::cout << "|\n";
        }
        print_table_foot(col_width_interp_time);

        for (std::size_t i = 0; i < dim; ++i) {
            std::cout << std::format(
                "\n{}D derivative evaluation along {}{} dimension (2^{}, "
                "random and sequential), time consumption(ns) per eval\n",
                dim, i,
                i == 1   ? "st"
                : i == 2 ? "nd"
                         : "th",
                eval_count_power);
            constexpr std::size_t col_width_eval_time = 16;
            print_table_head(col_width_eval_time);
            p = min_len_power;
            for (auto& row : dimensional_result) {
                std::cout << "|2^" << std::setw(col_width_1 - 3) << std::left
                          << p++;
                for (auto& ts : row) {
                    std::cout
                        << "|" << std::setw(col_width_eval_time / 2 - 1)
                        << std::right
                        << duration<double, nanoseconds::period>(ts[2 * i + 2])
                                   .count() /
                               eval_count
                        << ',' << std::setw((col_width_eval_time - 1) / 2)
                        << std::right
                        << duration<double, nanoseconds::period>(ts[2 * i + 3])
                                   .count() /
                               eval_count;
                }
                std::cout << "|\n";
            }
            print_table_foot(col_width_eval_time);
        }
        ++dim;
    }
    std::cout << std::setprecision(default_precision);

    return 0;
}
