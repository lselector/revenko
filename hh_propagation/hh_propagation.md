
Hodgkin Huxley Propagation of Action Potential

Prompt:

Please do math model of propagation of action potential along a nerve fiber. Please select reasonable length and duration to demonstrate propagation. As this calculation requires integration along two parameters (time and distance), please choose appropriate grid integration method. Probably Crank–Nicolson method (an implicit, second-order finite difference method). Or something similar. Please create python code, run it, provide the description, results, and graph

Response:

I modeled a spike travelling along a squid giant axon. A 1 ms stimulus at one end produces an action potential that moves down the fiber at about 12 m/s. The Python script and the three-panel graph are attached.
Model

This is the Hodgkin-Huxley cable equation:

C·∂V/∂t = (a / 2Rₐ)·∂²V/∂x² − I_ion(V, m, h, n) + I_stim

    Axon: I used squid giant axon values, with radius a = 238 µm and axial resistivity Rₐ = 35.4 Ω·cm. The diffusion coefficient is D = a/(2RₐC) ≈ 0.336 cm²/ms.

    Ionic currents: These are the same Na⁺, K⁺ and leak currents as in the single-spike script.

    Domain: The fiber is 6 cm long and the run lasts 10 ms.

    Ends: Both ends are sealed, meaning no current leaks out.

    Stimulus: A 300 µA/cm² pulse lasts 1 ms and covers the first 2 mm. My first try, 40 µA/cm² over 1 mm, did not fire a spike. The current spreads into the neighboring fiber too fast, so I raised the amplitude and widened the region.

Numerical method

I used Strang operator splitting. Each time step does three things:

    It advances the local ionic and gating equations for half a step, using RK4 at every grid point.

    It advances the diffusion term for a full step with Crank-Nicolson, which is implicit and second-order. This needs one tridiagonal solve per step.

    It advances the ionic and gating equations for the second half step with RK4.

The whole scheme is second-order in both time and space. Crank-Nicolson stays stable even though the diffusion number is large (r = D·Δt/Δx² ≈ 33.6). An explicit scheme would need Δt below about 0.0015 ms. The grid has 601 points (Δx = 0.01 cm) and 1000 steps (Δt = 0.01 ms).
Results

    Peak voltage: The peak reaches about +46.8 mV, a full-size spike.

    Conduction velocity: I measured the time the 0 mV crossing took to travel between x = 1.5 cm and x = 4.5 cm. That gave about 1.23 cm/ms, or about 12.3 m/s.

    Shape: The spike keeps its shape and speed all the way along the fiber.

The graph has three panels:

    A space-time heat map of voltage, where the spike shows up as a diagonal band.

    Voltage against time at five positions, showing the spike arriving later further along the fiber.

    Voltage against position at five times, showing the spike moving along the axon.

This is the original 6.3 °C Hodgkin-Huxley model. Their experimentally measured velocity was about 21 m/s, so 12.3 m/s is lower. I did not check why. Part of the gap may come from the 0.01 cm grid or from how I measured the crossing.

Files:
Script: hh_propagation.py
Graphs: hh_propagation.png
