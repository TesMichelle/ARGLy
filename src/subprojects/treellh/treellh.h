#pragma once

#include <vector>
#include <span>
#include <cmath>
#include <algorithm>
#include <cstddef>
#include <utility>
#include <tskit.h>

#include <iostream>

namespace treellh
{
    template <typename T>
    class MatrixView
    {
        private:
            T *data_;
            size_t rows_;
            size_t cols_;
        public:
            MatrixView(T *data, size_t rows, size_t cols)
                : data_(data), rows_(rows), cols_(cols) {}

            size_t rows() const { return rows_; }
            size_t cols() const { return cols_; }
            T& operator()(size_t row, size_t col) const { return data_[row * cols_ + col]; }
    };

    template <typename T>
    class Tensor3DView
    {
        private:
            T *data_;
            size_t dim0_;
            size_t dim1_;
            size_t dim2_;
        public:
            Tensor3DView(T *data, size_t dim0, size_t dim1, size_t dim2)
                : data_(data), dim0_(dim0), dim1_(dim1), dim2_(dim2) {}

            size_t dim0() const { return dim0_; }
            size_t dim1() const { return dim1_; }
            size_t dim2() const { return dim2_; }
            T& operator()(size_t i, size_t j, size_t k) const
            {
                return data_[(i * dim1_ + j) * dim2_ + k];
            }
    };

    using DoubleMatrixView = MatrixView<double>;
    using ConstDoubleMatrixView = MatrixView<const double>;
    using IntMatrixView = MatrixView<int>;
    using DoubleTensor3DView = Tensor3DView<double>;
    using ConstDoubleTensor3DView = Tensor3DView<const double>;

    class DenseMatrix
    {
        private:
            size_t rows_ = 0;
            size_t cols_ = 0;
            std::vector<double> data_;
        public:
            DenseMatrix() = default;
            DenseMatrix(size_t rows, size_t cols, double value = 0)
                : rows_(rows), cols_(cols), data_(rows * cols, value) {}

            size_t rows() const { return rows_; }
            size_t cols() const { return cols_; }
            size_t size() const { return data_.size(); }
            const std::vector<double>& data() const { return data_; }
            std::vector<double>& data() { return data_; }

            DoubleMatrixView view() { return DoubleMatrixView(data_.data(), rows_, cols_); }
            ConstDoubleMatrixView view() const
            {
                return ConstDoubleMatrixView(data_.data(), rows_, cols_);
            }

            double& operator()(size_t row, size_t col) { return data_[row * cols_ + col]; }
            double operator()(size_t row, size_t col) const { return data_[row * cols_ + col]; }
    };

    class DenseTensor3D
    {
        private:
            size_t dim0_ = 0;
            size_t dim1_ = 0;
            size_t dim2_ = 0;
            std::vector<double> data_;
        public:
            DenseTensor3D() = default;
            DenseTensor3D(size_t dim0, size_t dim1, size_t dim2, double value = 0)
                : dim0_(dim0), dim1_(dim1), dim2_(dim2), data_(dim0 * dim1 * dim2, value) {}

            size_t dim0() const { return dim0_; }
            size_t dim1() const { return dim1_; }
            size_t dim2() const { return dim2_; }
            size_t size() const { return data_.size(); }
            const std::vector<double>& data() const { return data_; }
            std::vector<double>& data() { return data_; }

            DoubleTensor3DView view() { return DoubleTensor3DView(data_.data(), dim0_, dim1_, dim2_); }
            ConstDoubleTensor3DView view() const
            {
                return ConstDoubleTensor3DView(data_.data(), dim0_, dim1_, dim2_);
            }

            double& operator()(size_t i, size_t j, size_t k)
            {
                return data_[(i * dim1_ + j) * dim2_ + k];
            }
            double operator()(size_t i, size_t j, size_t k) const
            {
                return data_[(i * dim1_ + j) * dim2_ + k];
            }
    };

    class CoalTable
    {
        private:
            std::vector<double> time_;
            int pit_;
        public:
            CoalTable();
            CoalTable(const std::vector<double>&);
            CoalTable(const int&, const int&);

            int size() const;

            double get_likelyhood() const;

            CoalTable operator+(const CoalTable &B);
            CoalTable operator-(const CoalTable &B);
    };

    struct Node
    {
        int population = -1;
        double time = -1;
        bool is_fixed = false;
        bool is_skipped = false;
    };

    struct PopulationSizeProfile
    {
        std::vector<double> boundaries; // Ascending: 0,...,split1.
        std::vector<double> sizes; // Epoch (left,right], youngest first.
    };

    class Scenario_Computer
    {
        friend class TreeLikelihoodCache;
        private:
            const tsk_treeseq_t &ts_;
            std::vector<int> sample_population_;

            std::vector<Node> nodes_;

            std::vector<bool> is_fixed_;
            std::vector<int> population_;
            std::vector<tsk_id_t> lower_nodes_split_1_;
            std::vector<tsk_id_t> time_ordered_tree_nodes_ids_;

            int lower_split_2_out_linages_num_;

            int node_below_split_1_index_;

            int log_scenarios_num_;
            int sc_lineages_num_[2];
            int lineages_num_lower_migration_;

            double migration_time_;
            double migration_prob_;
            double split_1_time_;
            double split_2_time_;
            double split_1_prop_;
            double split_2_prop_;

            std::vector<double> N_;
            PopulationSizeProfile base_profile_, ghost_profile_;
            double inverse_2N_at(int population, double time) const;
            double integrated_inverse_2N(int population, double upper, double lower) const;

            int outgroup_data_index_;
            int admixed_data_index_;
            int base_pop_index_ = 0;
            int ghost_pop_index_ = 1;
            int outgroup_pop_index_ = 2;
        public:
            Scenario_Computer(const tsk_treeseq_t&, std::span<const double>, const std::vector<int>&, int, int);
            void set_population_profiles(PopulationSizeProfile base, PopulationSizeProfile ghost);

            int compute_lower_nodes_split_1(const tsk_tree_t&);
            int compute_fixed_nodes(const tsk_tree_t&);
            int compute_skipped_nodes(const tsk_tree_t&);
            int compute_log_scenarios_num();

            int compute_scenarious();

            std::vector<uint64_t> generate_abacaba(uint64_t);

            int set_subtree_population(const tsk_tree_t&, tsk_id_t, int, double);
            int set_outgroup(const tsk_tree_t&, tsk_id_t*, tsk_size_t);
            int set_scenario(const tsk_tree_t&, uint64_t);
            int check_scenario(const tsk_tree_t&);
            int check_imposible_split_2(const tsk_tree_t&);

            double find_lowest_coal(const tsk_tree_t&, std::span<const tsk_id_t>, std::span<const tsk_id_t>);

            int sort_by_time(const tsk_tree_t&);
            int debug_sort_by_time(const tsk_tree_t&);

            double smart_llh(double, double, 
                std::span<const int>, std::span<int>);
            double smart_llh_to_nodes(double, double, 
                std::span<const int>, std::span<int>, DoubleMatrixView, IntMatrixView,
                DoubleMatrixView,
                DoubleMatrixView,
                std::span<double>, size_t);

            DenseTensor3D compute_grid_fast(
                const tsk_tree_t &, std::vector<double>, std::vector<double>,
                std::vector<std::vector<double>> = {});
            std::pair<DenseTensor3D, DenseTensor3D> compute_grid_ratio_fast(
                const tsk_tree_t &, std::vector<double>, std::vector<double>,
                std::vector<std::vector<double>>, tsk_id_t sample_id,
                bool truncate_below_migration = false);

            /**
             * @brief Устаревший прямой расчёт логарифма правдоподобия одного дерева.
             *
             * Перебирает все варианты отнесения линий к базовой и призрачной
             * популяциям в момент первого разделения, учитывает вероятность
             * миграции и добавляет общие вклады до разделения и после миграции.
             * Режим CLI `--mode llh` суммирует результат по всем локальным деревьям.
             *
             * @warning Пока не рекомендуется использовать. При вероятности
             * миграции 0 функция может вернуть NaN, а при вероятности 1 учитывает
             * невозможные сценарии. Она также может дать конечный результат для
             * невозможной коалесценции admixed/outgroup, вернуть -inf из-за
             * потери малых весов при экспоненцировании или пропустить коалесценцию
             * точно в момент миграции. Для оценок отдельных деревьев используйте
             * TreeEnsemble::evaluate_trees(), для их суммы —
             * TreeEnsemble::evaluate(), а для оценок происхождения одного образца
             * из базовой и призрачной популяций — compute_llh_ratio().
             */
            double compute_llh(const tsk_tree_t&);

            // Log likelihoods for scenarios where sample_id originates from
            // the base population and from the ghost population, respectively.
            std::pair<double, double> compute_llh_ratio(
                const tsk_tree_t&, std::span<const double> parameters, tsk_id_t sample_id,
                bool truncate_below_migration = false);

        private:
            DenseTensor3D compute_grid_fast_impl(
                const tsk_tree_t &, std::vector<double>, std::vector<double>,
                std::vector<std::vector<double>>, tsk_id_t,
                DenseTensor3D* ghost_result, bool truncate_below_migration = false);

        public:

            void set_parameters(std::span<const double>);
            std::vector<tsk_id_t> get_lower_nodes_split_1();

            void print_lower_nodes_split_1();
    };

    std::vector<int> lower_node(const tsk_tree_t&, double split_time);
}
