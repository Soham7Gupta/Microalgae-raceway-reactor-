
# Micro-Algae Raceway Reactor: Control of pH, Dissolved Oxygen & Temperature

**Course Project | Advanced Process Control | IFAC 2026**

## 1. Overview

Microalgae convert sunlight, CO₂ and nutrients into biomass and have applications in biofuels, wastewater treatment, carbon capture and high-value products. Raceway ponds are among the most widely used large-scale cultivation systems due to their simple operation, low operating costs and scalability.

Maintaining suitable operating conditions is essential for stable biomass growth. This project focuses on controlling three key reactor variables:

| Variable | Significance | Manipulated Input |
|:--|:--|:--|
| **pH** | Determines CO₂ availability and affects culture health | CO₂ injection flow |
| **Dissolved Oxygen (DO)** | High concentrations of dissolved oxygen can inhibit growth | Air (aeration) flow |
| **Temperature** | Directly influences growth rate and culture survival | Heat exchanger flow and inlet temperature |

Biomass concentration and water depth, influenced by dilution and harvesting, are also monitored. Biomass productivity is incorporated into the controller performance cost.

The reactor is subject to time-varying environmental disturbances, including solar radiation, photosynthetically active radiation (PAR), ambient temperature, relative humidity and wind speed.

**Objective:** Maintain pH, dissolved oxygen and temperature near their respective setpoints despite environmental disturbances, while preserving biomass productivity.

Since the reactor was provided as protected MATLAB `.p` files, its governing equations and internal dynamics were inaccessible. Therefore, the system was treated as a black box and modelled using experimental input-output data.

## 2. Methodology

### 2.1 System Identification

An ARMAX model was identified for each reactor output using the MATLAB System Identification Toolbox. The models were developed using data from 18 experiments, with normalized data divided into 80% training and 20% validation sets.

### 2.2 State-Space Modelling

The identified ARMAX models were converted into state-space representations and combined into a MIMO system:

\[
x(k+1)=Ax(k)+Bu(k)
\]

\[
y(k)=Cx(k)+Du(k)
\]

All eigenvalues of the system matrix \(A\) lie inside the unit circle, indicating discrete-time stability. However, several eigenvalues are close to 0.99, suggesting relatively slow system dynamics.

### 2.3 Model Predictive Control (MPC)

An MPC controller was developed using the identified state-space model to regulate pH, dissolved oxygen and temperature through CO₂ injection, aeration and heat exchanger manipulation.

### 2.4 Controller Comparison

The MPC controller was evaluated against:

- **Traditional controller:** A conventional on/off and PID-based control strategy.
- **Baseline controller:** The reference controller provided with the reactor model.

All controllers were evaluated using a dynamic cost function incorporating pH, dissolved oxygen, temperature and biomass productivity. Lower cost indicates better performance.

### 2.5 State Estimation

A Kalman filter-based state estimator was incorporated into the MPC control loop to estimate the internal system states. The implementation remains confidential and is not currently included in the repository.

## 3. Results and Discussion

### 3.1 System Identification: Training Fit

The identified models achieved the following training fits:

| Reactor Output | Training Fit (%) |
|:--|--:|
| Biomass concentration | 45.24 |
| pH | 71.18 |
| Dissolved oxygen | 77.06 |
| Water depth | -88.03 |
| Temperature | 90.81 |

Temperature and dissolved oxygen showed relatively good model fits, whereas biomass concentration and water depth remained challenging to model accurately.

### 3.2 Controller Performance

The following table compares the normalized control costs of the three strategies. The baseline total cost is normalized to 1.

| Performance Metric | Baseline | Traditional | MPC |
|:--|--:|--:|--:|
| pH | 0.3333 | 2.4646 | 0.8412 |
| Dissolved Oxygen | 0.3333 | 0.6565 | 0.2239 |
| Temperature | 0.5000 | 0.9608 | 0.5463 |
| Productivity | 0.1667 | 0.1569 | 0.1512 |
| **Total Cost** | **1.0000** | **3.9249** | **1.4602** |

### 3.3 Key Observations

- **Overall performance:** MPC reduces the total control cost by approximately 63% compared with traditional control (3.9249 to 1.4602).
- **pH regulation:** MPC reduces the pH cost by approximately 66% compared with traditional control (2.4646 to 0.8412). However, pH remains the most challenging variable due to its sensitivity to environmental disturbances.
- **Dissolved oxygen:** MPC achieves a lower cost than both the baseline (0.2239 vs. 0.3333) and traditional control (0.6565).
- **Temperature regulation:** MPC improves significantly over traditional control and achieves performance close to the baseline (0.5463 vs. 0.5000).
- **Biomass productivity:** Productivity costs remain comparable across all three control strategies.

Although MPC substantially outperforms traditional control, it does not outperform the provided baseline in terms of total cost (1.4602 vs. 1.0000). This limitation is partly attributable to the use of an approximate black-box model rather than the exact reactor dynamics.

## 4. Repository Structure and Code Availability

The main implementation files are organized as follows:

| Component | File / Directory | Availability |
|:--|:--|:--|
| ARMAX identification and state-space modelling | [`My MPC Model/modelidf5.m`](My%20MPC%20Model/modelidf5.m) | Available |
| MPC controller implementation | [`My MPC Model/`](My%20MPC%20Model/) | Available |
| Kalman filter state estimator | Not included | Confidential |

The Kalman filter implementation is currently confidential and has not been released.

## 5. Conclusion

This project demonstrates the application of data-driven system identification and Model Predictive Control to a microalgae raceway reactor with inaccessible internal dynamics.

The identified ARMAX models enabled the development of a MIMO state-space representation, which was subsequently used to design an MPC controller for pH, dissolved oxygen and temperature regulation.

MPC substantially outperformed traditional control, reducing the overall control cost by approximately 63%, and achieved better dissolved oxygen regulation than the provided baseline controller.

However, the MPC controller did not outperform the baseline in total cost. Improving the accuracy of the identified model, particularly for biomass concentration and water depth, could help close this performance gap, with pH regulation remaining a key challenge.

## Author

**Soham Gupta**  
 

