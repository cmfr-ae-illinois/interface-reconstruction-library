#include "testcases.h"
#include "irl/ml_classification/ml_classifier.h"

int main (int argc, char* argv[]) {
    //IRL::InertiaClassifier inertia_classifier(stencil_size, 1, 0.85, 1.5);
    //IRL::MLClassifier_E3NN ml(stencil_size, hidden_size1, hidden_size2, hidden_size3, output_size);
    // int stencil_size = 5;
    // int canonicalize_symmetries = 48;
    // float noise_stddev = 0.0f;
    // float epsilon_connectivity = 1e-12f;
    // int include_Moments = 0;
    // IRL::MLClassifier ml(stencil_size, epsilon_connectivity, canonicalize_symmetries, noise_stddev, include_Moments);
    IRL::MLClassifier ml;

    //ml.loadmodel("ml_classifier_model.pt");
    //ml.loadModel("/home/quirin/mlcfd/Datasets/SixClasses/Paper/s5_2M/0thMoments/stable_run_models/2026-11-01_082256/run_8_most_agreeing/ml_model.pt"); // Paper zeroth moments most agreeing
    ml.loadModel("/home/quirin/mlcfd/Datasets/SixClasses/Paper/s5_2M/1stMoments/stable_run_models/2026-11-01_121050/run_2_most_agreeing/ml_model.pt"); //Paper 1st moments mostagreeing

    shell_testcase(ml);
    return 0;
}