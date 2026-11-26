# Micro-Algae Raceway Reactor: Control of pH, Dissolved Oxygen & Temperature

Course project for Advanced Process Control, IFAC2026

## Problem

Microalgae turn sunlight, CO₂ and nutrients into biomass and are used for biofuels, wastewater treatment, carbon capture and high-value products. Raceway ponds are the most common large-scale cultivation system because they are simple, cheap to run and easy to scale.

Biomass growth in a raceway depends on keeping the culture in a narrow operating window. This project controls three variables:

- **pH:** affects CO₂ availability and culture health. Controlled mainly through CO₂ injection flow.
- **Dissolved oxygen (DO):** photosynthesis produces O₂, which becomes inhibitory at high levels. Controlled mainly through air (aeration) flow.
- **Temperature:** directly affects growth rate and culture survival. Controlled through heat exchanger flow and inlet temperature.

Biomass concentration and water depth (affected by dilution and harvesting) are also measured, and biomass productivity is included in the performance cost.

The main disturbances are solar radiation, PAR, ambient temperature, relative humidity and wind speed. They change throughout the day and make tight control difficult.

**Objective:** keep pH, DO and temperature near their targets despite these disturbances, while maintaining biomass productivity.

The plant was provided as protected .p files, so its dynamics were not accessible. The reactor was treated as a black box.

## Approach

1. **System identification:** An ARMAX model was fitted for each reactor output using the MATLAB System Identification Toolbox, with data from 18 experiments (normalized, 80% training and 20% validation).
2. **State-space model:** The ARMAX models were converted to state-space form and combined into one MIMO model, x(k+1) = Ax(k) + Bu(k) and y(k) = Cx(k) + Du(k). All eigenvalues of A lie inside the unit circle, so the model is stable, though several are near 0.99, which indicates slow dynamics.
3. **Model Predictive Control:** An MPC controller was built on this model to regulate pH, DO and temperature using CO₂, air and heat-exchanger actions.
4. **Comparison:** MPC was compared against a traditional controller (basically on/off PID) and a provided baseline controller, using a dynamic cost function over pH, DO, temperature and productivity.
5. **State estimation:** A Kalman filter state estimator was added to the control loop. Code is confidential and not released as of now.

## Results

**Model fit (training)**

- Biomass: 45.24%
- pH: 71.18%
- DO: 77.06%
- Water depth: −88.03%
- Temperature: 90.81%

**Control cost (lower is better, baseline total = 1)**

- Baseline: pH 0.3333, DO 0.3333, Temperature 0.5000, Productivity 0.1667, **Total 1.0000**
- Traditional: pH 2.4646, DO 0.6565, Temperature 0.9608, Productivity 0.1569, **Total 3.9249**
- MPC: pH 0.8412, DO 0.2239, Temperature 0.5463, Productivity 0.1512, **Total 1.4602**

**Takeaways**

- **Overall:** MPC cuts total cost by about 63% compared with traditional control (3.9249 to 1.4602).
- **pH:** MPC reduces the pH cost by about 66% versus traditional control (2.4646 to 0.8412), but pH remains the hardest variable to control because of its sensitivity to disturbances.
- **DO:** MPC controls DO better than the baseline (0.2239 vs 0.3333) and much better than traditional control (0.6565).
- **Temperature:** MPC improves on traditional control (0.9608 to 0.5463) and comes close to the baseline (0.5000).
- **Productivity:** comparable across all three controllers.
- MPC does not beat the baseline overall (1.4602 vs 1.0000), because it works from an approximate black-box model rather than the exact reactor dynamics.

## Code Availability

- ARMAX identification and state-space model: My MPC Model/modelidf5.m
- MPC controller: My MPC Model
- Kalman filter state estimator: confidential, not released as of now

## Conclusion

A data-driven ARMAX model with MPC regulates pH, DO and temperature much better than traditional on/off control, even without access to the plant equations, and it beats the baseline on DO. Closing the remaining gap, especially for pH, would require a more accurate identified model, since the biomass and water depth fits are weak.

## Author

Soham Gupta, 2023CHB1083
Advanced Process Control
