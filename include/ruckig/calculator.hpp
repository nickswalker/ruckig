#pragma once

#include <ruckig/calculator_local.hpp>
#include <ruckig/calculator_target.hpp>
#include <ruckig/input_parameter.hpp>
#include <ruckig/trajectory.hpp>


namespace ruckig {

//! Internal interface for the main calculator and its hyperparameters
template<size_t DOFs, template<class, size_t> class CustomVector = StandardVector>
class Calculator {
    inline bool use_waypoints_trajectory(const InputParameter<DOFs, CustomVector>& input) {
        return !input.intermediate_positions.empty() && input.control_interface == ControlInterface::Position;
    }

public:
    //! Calculator for state-to-state trajectories
    TargetCalculator<DOFs, CustomVector> target_calculator;

    //! Offline calculator for trajectories with intermediate waypoints
    LocalWaypointsCalculator<DOFs, CustomVector> waypoints_calculator;

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Calculator() { }

    template<size_t D = DOFs, typename std::enable_if<(D >= 1), int>::type = 0>
    explicit Calculator(size_t max_waypoints):
        waypoints_calculator(LocalWaypointsCalculator<DOFs, CustomVector>(max_waypoints))
        { }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit Calculator(size_t dofs):
        target_calculator(TargetCalculator<DOFs, CustomVector>(dofs)),
        waypoints_calculator(LocalWaypointsCalculator<DOFs, CustomVector>(dofs))
        { }

    template<size_t D = DOFs, typename std::enable_if<(D == 0), int>::type = 0>
    explicit Calculator(size_t dofs, size_t max_waypoints):
        target_calculator(TargetCalculator<DOFs, CustomVector>(dofs)),
        waypoints_calculator(LocalWaypointsCalculator<DOFs, CustomVector>(dofs, max_waypoints))
        { }

    //! Calculate the time-optimal waypoint-based trajectory
    template<bool throw_error>
    Result calculate(const InputParameter<DOFs, CustomVector>& input, Trajectory<DOFs, CustomVector>& trajectory, double delta_time, bool& was_interrupted) {
        if (use_waypoints_trajectory(input)) {
            return waypoints_calculator.template calculate<throw_error>(input, trajectory, delta_time, was_interrupted);
        }

        return target_calculator.template calculate<throw_error>(input, trajectory, delta_time, was_interrupted);
    }

    //! Continue the trajectory calculation
    template<bool throw_error>
    Result continue_calculation(const InputParameter<DOFs, CustomVector>& input, Trajectory<DOFs, CustomVector>& trajectory, double delta_time, bool& was_interrupted) {
        if (use_waypoints_trajectory(input)) {
            return waypoints_calculator.template continue_calculation<throw_error>(input, trajectory, delta_time, was_interrupted);
        }

        return target_calculator.template continue_calculation<throw_error>(input, trajectory, delta_time, was_interrupted);
    }
};

} // namespace ruckig
