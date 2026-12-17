#include <torch/torch.h>

namespace IRL {
    struct Net : torch::nn::Module {
        // Define the four linear layers: three hidden layers and one output layer
        torch::nn::Linear fc1, fc2, fc3, fc4;

        // Constructor to initialize the layers
        Net(int input_size, int hidden_size1, int hidden_size2, int hidden_size3, int output_size)
            : fc1(input_size, hidden_size1),  // First hidden layer
            fc2(hidden_size1, hidden_size2), // Second hidden layer
            fc3(hidden_size2, hidden_size3), // Third hidden layer
            fc4(hidden_size3, output_size)   // Output layer
        {
            // Register the layers as sub-modules
            register_module("fc1", fc1);
            register_module("fc2", fc2);
            register_module("fc3", fc3);
            register_module("fc4", fc4);
        }

        // Forward pass definition with ReLU activation after each hidden layer
        torch::Tensor forward(torch::Tensor x) {
            x = torch::relu(fc1(x));  // Apply first hidden layer + ReLU activation
            x = torch::relu(fc2(x));  // Apply second hidden layer + ReLU activation
            x = torch::relu(fc3(x));  // Apply third hidden layer + ReLU activation
            x = fc4(x);               // Apply output layer
            return x;
        }
    };
}

// #include <torch/torch.h>

// namespace IRL {
//     struct Net : torch::nn::Module {
//         // Three hidden layers and one output layer
//         torch::nn::Linear fc1, fc2, fc3, fc4;

//         // Residual projections for the last two hidden layers
//         torch::nn::Linear skip2, skip3;

//         Net(int input_size, int hidden_size1, int hidden_size2, int hidden_size3, int output_size)
//             : fc1(input_size, hidden_size1),
//               fc2(hidden_size1, hidden_size2),
//               fc3(hidden_size2, hidden_size3),
//               fc4(hidden_size3, output_size),

//               skip2(hidden_size1, hidden_size2),
//               skip3(hidden_size2, hidden_size3)
//         {
//             // Register linear layers
//             register_module("fc1", fc1);
//             register_module("fc2", fc2);
//             register_module("fc3", fc3);
//             register_module("fc4", fc4);

//             // Register residual projections
//             register_module("skip2", skip2);
//             register_module("skip3", skip3);
//         }

//         torch::Tensor forward(torch::Tensor x) {
//             // First hidden layer: Linear + SiLU
//             x = torch::silu(fc1(x));

//             // Second hidden layer: residual connection
//             auto residual2 = skip2(x);
//             x = torch::silu(fc2(x)) + residual2;

//             // Third hidden layer: residual connection
//             auto residual3 = skip3(x);
//             x = torch::silu(fc3(x)) + residual3;

//             // Output layer: raw logits
//             x = fc4(x);

//             return x;
//         }
//     };
// }