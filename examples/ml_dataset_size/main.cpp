// #include <vtkCellCenters.h>
// #include "irl/ml_classification/ml_classifier.h"
// #include "irl/ml_classification/vtk_in.h"
// #include "irl/ml_classification/inertia_classifier.h"
// #include "irl/ml_classification/data_gen.h"

// #include <vector>
// #include <array>
// #include <string>
// #include <iostream>
// #include <fstream>
// #include <stdexcept>
// #include <algorithm>
// #include <filesystem>
// #include <iomanip>

// namespace fs = std::filesystem;

// int main (int argc, char* argv[]) {
    
//     // Classifier parameters
//     int stencil_size = 5;
//     int include_Moments = 1;
//     bool include_Surface_Area = false;
//     bool include_Eigenvalues = false;
//     float epsilon_connectivity = 1e-12f;

//     // Preprocessing parameters
//     int canonicalize_symmetries = 48;
//     float noise_stddev = 0.0f;

//     // Net Parameters
//     int hidden_size1 = 256;
//     int hidden_size2 = 64;
//     int hidden_size3 = 32;
//     int output_size = 6; //CHANGED 4 to 6

//     // Study parameters
//     const int small_batch_increment = 16;       
//     const int large_batch_increment = 128;
//     const int switch_to_large_after_no_batches = 128;
//     const int max_total_large_increments = 20; //= total 4*1024k *64 = 262k
//     int no_batches = 0;
//     int batch_size = 64;
                                        
//     const int small_steps =
//         switch_to_large_after_no_batches / small_batch_increment;

//     const int max_steps =
//         small_steps + max_total_large_increments -1;

//     const double min_improvement = 0.005; // absolute accuracy improvement

//     const std::string base_dir = "/home/quirin/mlcfd/Datasets/SixClasses/NoEllipsoidLigTips/s5_2M/DatasetStudy/";
    
//     fs::create_directories(base_dir);

//     std::vector<double> accuracies;
//     std::vector<int> batch_counts;
//     std::vector<long long> sample_counts;

//     std::string previous_dataset_file;

//     for (int step = 1; step <= max_steps; ++step) {
//         int total_batches;

//         if (step <= small_steps) {
//             total_batches = step * small_batch_increment;
//             no_batches = small_batch_increment;
//         } else {
//             int large_step = step - small_steps;
//             total_batches =
//                 switch_to_large_after_no_batches
//                 + large_step * large_batch_increment;
//             no_batches = large_batch_increment;
//         }

//         long long total_samples =
//             static_cast<long long>(total_batches) * batch_size;

//         std::string dataset_name =
//             "s5size" + std::to_string(total_batches) + "x" + std::to_string(batch_size);
//         const std::string dataset_dir = base_dir + dataset_name;
//         const std::string dataset_file = dataset_dir + "/data.bin";

//         std::cout << "\n========================================\n";
//         std::cout << "Step " << step << " / " << max_steps << "\n";
//         std::cout << "Dataset       : " << dataset_name << "\n";
//         std::cout << "Total batches : " << total_batches << "\n";
//         std::cout << "Total samples : " << total_samples << "\n";
//         std::cout << "========================================\n";

//         double final_acc = 0.0;

//         {
//             IRL::MLClassifier ml(stencil_size, epsilon_connectivity, canonicalize_symmetries, noise_stddev, include_Moments, include_Surface_Area, include_Eigenvalues, hidden_size1, hidden_size2, hidden_size3, output_size);
//             ml.setNoBatches(no_batches);
//             if (step == 1) {
//                 ml.generateDataset();        // generates 2048 * 64 samples
//             } else {
//                 ml.appendDataset(previous_dataset_file, false); // load old + append 2048*64
//             }

//             ml.saveDataset(dataset_dir);     // save current full dataset under new name
//             previous_dataset_file = dataset_file;

//             ml.preprocess_data();
//             final_acc = ml.trainModel();

//             std::cout << "Final validation loss: " << final_acc << "\n";
//         } // ml destroyed here, freeing dataset/model memory

//         accuracies.push_back(final_acc);
//         batch_counts.push_back(total_batches);
//         sample_counts.push_back(total_samples);

//         {
//             std::ofstream out(base_dir + "dataset_size_results.txt");
//             out << std::fixed << std::setprecision(6);
//             out << "step total_batches total_samples final_test_accuracy\n";
//             for (size_t i = 0; i < accuracies.size(); ++i) {
//                 out << (i + 1) << " "
//                     << batch_counts[i] << " "
//                     << sample_counts[i] << " "
//                     << accuracies[i] << "\n";
//             }
//         }

//         if (accuracies.size() >= 2) {
//             const double improvement =
//                 accuracies.back() - accuracies[accuracies.size() - 2];

//             std::cout << "Improvement over previous size: "
//                       << improvement << "\n";
//             /*
//             if (improvement < min_improvement) {
//                 std::cout << "Stopping criterion reached.\n";
//                 break;
//             }*/
//         }
//     }

//     std::cout << "\n=== Dataset size study finished ===\n";
//     for (size_t i = 0; i < accuracies.size(); ++i) {
//         std::cout << "Batches: " << batch_counts[i]
//                   << ", Samples: " << sample_counts[i]
//                   << ", Final validation loss: " << accuracies[i] << "\n"; // changed from accuracy to loss in ml.train() return, variable names in this example are not adjusted
//     }
    
//     return 0;
// }

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <tuple>
#include <utility>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <vtkCellCenters.h>
#include "irl/ml_classification/ml_classifier.h"

namespace fs = std::filesystem;

// Read the native binary layout written by MLClassifier::saveDataset().
// All feature rows are stored first; all integer labels follow them.
class BinaryDataset {
public:
    explicit BinaryDataset(const std::string& path, size_t expected_dim)
        : in_(path, std::ios::binary) {
        if (!in_) throw std::runtime_error("Cannot open " + path);
        readExact(&samples_, sizeof(samples_));
        readExact(&dim_, sizeof(dim_));
        if (samples_ == 0 || dim_ != expected_dim)
            throw std::runtime_error("Unexpected sample count or feature dimension");

        const auto row_bytes = dim_ * sizeof(float);
        const auto max_offset = static_cast<uintmax_t>(
            std::numeric_limits<std::streamoff>::max());
        if (samples_ > (max_offset - header_bytes) / (row_bytes + sizeof(int)))
            throw std::runtime_error("Dataset too large for stream offsets");
        labels_offset_ = header_bytes + samples_ * row_bytes;
        const auto expected_bytes = labels_offset_ + samples_ * sizeof(int);
        if (fs::file_size(path) != expected_bytes)
            throw std::runtime_error("Unexpected binary file size: " + path);
    }

    size_t size() const { return samples_; }

    // Append source rows [first, last) to the supplied in-memory vectors.
    void appendRange(size_t first, size_t last,
                     std::vector<std::vector<float>>& states,
                     std::vector<int>& labels) {
        if (first > last || last > samples_ || states.size() != labels.size())
            throw std::runtime_error("Invalid source range or vector sizes");
        const size_t count = last - first;
        if (count == 0) return;
        const size_t offset = states.size();
        states.resize(offset + count);
        labels.resize(offset + count);

        seek(header_bytes + first * dim_ * sizeof(float));
        for (size_t i = offset; i < offset + count; ++i) {
            states[i].resize(dim_);
            readExact(states[i].data(), dim_ * sizeof(float));
        }
        // IMPORTANT: use the FULL file's label offset, not the prefix size.
        seek(labels_offset_ + first * sizeof(int));
        readExact(labels.data() + offset, count * sizeof(int));
    }

private:
    static constexpr size_t header_bytes = 2 * sizeof(size_t);
    std::ifstream in_;
    size_t samples_ = 0;
    size_t dim_ = 0;
    uintmax_t labels_offset_ = 0;

    void seek(uintmax_t offset) {
        in_.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
        if (!in_) throw std::runtime_error("Dataset seek failed");
    }
    void readExact(void* data, size_t bytes) {
        if (!in_.read(reinterpret_cast<char*>(data),
                      static_cast<std::streamsize>(bytes)))
            throw std::runtime_error("Incomplete dataset read");
    }
};

struct StudyResult {
    double validation_loss;
    double test_loss;
    size_t epochs_run;
};

// Study-specific adapter: leaves the regular MLClassifier API unchanged.
class DatasetSizeClassifier : public IRL::MLClassifier {
public:
    using IRL::MLClassifier::MLClassifier;

    void loadHoldouts(BinaryDataset& source) {
        if (!statesV.empty()) throw std::runtime_error("Already initialized");
        const size_t total = source.size();
        train_pool_ = total * 70 / 100;
        const size_t test_end = total * 85 / 100;
        test_count_ = test_end - train_pool_;
        val_count_ = total - test_end;
        if (train_pool_ < 512 || test_count_ == 0 || val_count_ == 0)
            throw std::runtime_error("Dataset too small for this 10-step study");

        // In memory: [fixed test][fixed validation][growing training prefix].
        appendAndPreprocess(source, train_pool_, total);
    }

    size_t trainingPoolSize() const { return train_pool_; }
    size_t testSize() const { return test_count_; }
    size_t validationSize() const { return val_count_; }

    void growTrainingPrefix(BinaryDataset& source, size_t n) {
        if (n < loaded_train_ || n > train_pool_ || n == 0)
            throw std::runtime_error("Invalid training prefix size");
        // Read and preprocess ONLY samples not already loaded.
        appendAndPreprocess(source, loaded_train_, n);
        loaded_train_ = n;
    }

    StudyResult trainPrefix(uint64_t model_seed) {
        if (loaded_train_ == 0) throw std::runtime_error("No training samples");
        // Independent model initialization and fresh AdamW state at every size.
        setSeed(model_seed);
        optimizer = std::make_unique<torch::optim::AdamW>(
            net.parameters(), torch::optim::AdamWOptions(learning_rate)
                .weight_decay(1e-4)
                .betas(std::make_tuple(0.9, 0.999))
                .eps(1e-8));

        const size_t train_start = test_count_ + val_count_;
        IRL::MyDataset train_dataset(&statesV, &labelsV,
                                     train_start, train_start + loaded_train_);
        IRL::MyDataset test_dataset(&statesV, &labelsV, 0, test_count_);
        IRL::MyDataset val_dataset(&statesV, &labelsV,
                                   test_count_, train_start);

        // Preserve the sampler used by MLClassifier::trainModel().
        using Sampler = torch::data::samplers::SequentialSampler;
        auto train_loader = torch::data::make_data_loader<Sampler>(
            std::move(train_dataset).map(torch::data::transforms::Stack<>()), batch_size);
        auto test_loader = torch::data::make_data_loader<Sampler>(
            std::move(test_dataset).map(torch::data::transforms::Stack<>()), batch_size);
        auto val_loader = torch::data::make_data_loader<Sampler>(
            std::move(val_dataset).map(torch::data::transforms::Stack<>()), batch_size);

        using Loader = std::remove_reference_t<decltype(*train_loader)>;
        IRL::Trainer<IRL::Net, Loader> trainer(
            net, *optimizer, train_loader.get(), test_loader.get(), val_loader.get(),
            epochs, reduce_lr_patience, early_stop_patience,
            &train_loss, &val_loss,
            nullptr,                 // no per-epoch test accuracy log requested
            &val_accuracy_vec,
            &final_test_loss, &final_test_accuracy,
            nullptr);               // no confusion matrix required
        trainer.train();

        // Trainer has restored its best checkpoint. Re-evaluate validation
        // so BOTH losses correspond to exactly the same network weights.
        net.eval();
        torch::NoGradGuard no_grad;
        double sum = 0.0;
        int64_t count = 0;
        for (auto& batch : *val_loader) {
            const auto logits = net.forward(batch.data);
            const auto loss = torch::nn::functional::cross_entropy(logits, batch.target);
            const int64_t bs = batch.target.size(0);
            sum += loss.item<double>() * static_cast<double>(bs);
            count += bs;
        }
        if (count == 0) throw std::runtime_error("Empty validation set");
        const double restored_val_loss = sum / static_cast<double>(count);
        if (!std::isfinite(restored_val_loss) || !std::isfinite(final_test_loss))
            throw std::runtime_error("Non-finite evaluation loss");
        return {restored_val_loss, final_test_loss, val_loss.size()};
    }

private:
    size_t train_pool_ = 0;
    size_t test_count_ = 0;
    size_t val_count_ = 0;
    size_t loaded_train_ = 0;

    void appendAndPreprocess(BinaryDataset& source, size_t first, size_t last) {
        const size_t old_size = statesV.size();
        source.appendRange(first, last, statesV, labelsV);
        std::array<size_t, 6> histogram{};
        for (size_t i = old_size; i < statesV.size(); ++i) {
            auto& state = statesV[i];
            if (labelsV[i] < 0 || labelsV[i] >= output_size || labelsV[i] >= 6)
                throw std::runtime_error("Invalid class label");
            ++histogram[static_cast<size_t>(labelsV[i])];
            if (!std::all_of(state.begin(), state.end(), [](float x) { return std::isfinite(x); }))
                throw std::runtime_error("Non-finite raw stencil");
            preprocess_stencil(state);
            if (state.size() != static_cast<size_t>(input_size) ||
                !std::all_of(state.begin(), state.end(), [](float x) { return std::isfinite(x); }))
                throw std::runtime_error("Invalid preprocessed stencil");
        }
        std::cout << "Loaded source rows [" << first << ", " << last
                  << "), class counts:";
        for (size_t c : histogram) std::cout << ' ' << c;
        std::cout << '\n';
    }
};

int main(int argc, char* argv[]) {
    try {
        if (argc != 3) {
            std::cerr << "Usage: " << argv[0] << " /path/to/data.bin /path/to/DatasetStudy\n";
            return 1;
        }
        const std::string dataset_file = argv[1];
        const fs::path output_dir = argv[2];
        fs::create_directories(output_dir);

        // Same model and preprocessing settings as the original example.
        constexpr int stencil_size = 5;
        constexpr int include_moments = 1;
        constexpr bool include_surface_area = false;
        constexpr bool include_eigenvalues = false;
        constexpr int batch_size = 64;
        constexpr int max_epochs = 50;
        constexpr int steps = 10;
        constexpr uint64_t model_seed = 42;
        constexpr size_t raw_dim = stencil_size * stencil_size * stencil_size *
            ((include_moments >= 1 ? 4 : 1) + (include_surface_area ? 1 : 0));

        BinaryDataset source(dataset_file, raw_dim);
        DatasetSizeClassifier ml(stencil_size, 1e-12f, 48, 0.0f,
                                 include_moments, include_surface_area, include_eigenvalues,
                                 256, 64, 32, 6);
        ml.updateTrainingParameters(0.001, batch_size, max_epochs, 4, 8);
        ml.loadHoldouts(source);

        std::ofstream out(output_dir / "dataset_size_results.txt");
        if (!out) throw std::runtime_error("Cannot open results file");
        out << std::setprecision(12);
        out << "step reference_samples train_samples validation_samples test_samples "
               "validation_loss test_loss epochs_run\n";
        out.flush();

        const size_t train_pool = ml.trainingPoolSize();
        size_t previous = 0;
        for (int step = 1; step <= steps; ++step) {
            const size_t divisor = size_t{1} << (steps - step);
            const size_t reference_samples = source.size() / divisor;
            // Approximate powers of two, aligned to batch size where possible.
            // Last step uses every sample in the training pool.
            const size_t n = step == steps ? train_pool :
                std::max<size_t>(batch_size, (train_pool / divisor / batch_size) * batch_size);
            if (n <= previous) throw std::runtime_error("Dataset too small for distinct prefixes");
            previous = n;

            std::cout << "\n========================================\n"
                      << "Step " << step << " / " << steps << '\n'
                      << "Training samples:   " << n << '\n'
                      << "Validation samples: " << ml.validationSize() << '\n'
                      << "Test samples:       " << ml.testSize() << '\n'
                      << "========================================\n";
            ml.growTrainingPrefix(source, n);
            const StudyResult result = ml.trainPrefix(model_seed);

            // Persist each result immediately, even if a later run fails.
            out << step << ' ' << reference_samples << ' ' << n << ' '
                << ml.validationSize() << ' ' << ml.testSize() << ' '
                << result.validation_loss << ' ' << result.test_loss << ' '
                << result.epochs_run << '\n';
            out.flush();
            if (!out) throw std::runtime_error("Failed to write results");
            std::cout << "Validation loss: " << result.validation_loss
                      << ", test loss: " << result.test_loss << '\n';
        }
        std::cout << "\nResults saved to " << output_dir / "dataset_size_results.txt" << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Dataset size study failed: " << e.what() << '\n';
        return 1;
    }
}
