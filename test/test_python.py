import numpy as np
import ruckig


def test_elementwise_assignment():
    inp = ruckig.InputParameter(3)
    assert inp.degrees_of_freedom == 3

    # Check default initialization
    assert inp.target_position == [0.0, 0.0, 0.0]

    # Element-wise assignment
    inp.target_position[0] = 0.5
    inp.target_position[1] = -1.5
    inp.target_position[2] = 2.5
    assert inp.target_position[0] == 0.5
    assert inp.target_position[1] == -1.5
    assert inp.target_position[2] == 2.5
    assert inp.target_position == [0.5, -1.5, 2.5]

    inp.current_position[0] = 0.1
    inp.current_velocity[1] = 0.2
    inp.current_acceleration[2] = 0.3
    assert inp.current_position[0] == 0.1
    assert inp.current_velocity[1] == 0.2
    assert inp.current_acceleration[2] == 0.3

    inp.target_velocity[0] = -0.4
    inp.target_acceleration[1] = -0.5
    assert inp.target_velocity[0] == -0.4
    assert inp.target_acceleration[1] == -0.5

    inp.max_velocity[0] = 3.0
    inp.max_acceleration[1] = 2.0
    inp.max_jerk[2] = 1.0
    assert inp.max_velocity[0] == 3.0
    assert inp.max_acceleration[1] == 2.0
    assert inp.max_jerk[2] == 1.0

    inp.max_position[0] = 10.0
    inp.min_position[0] = -10.0
    assert inp.max_position[0] == 10.0
    assert inp.min_position[0] == -10.0

    inp.enabled[0] = False
    assert not inp.enabled[0]
    assert inp.enabled[1]


def test_slice_assignment():
    inp = ruckig.InputParameter(3)
    inp.target_position[0:2] = [1.0, 2.0]
    assert inp.target_position == [1.0, 2.0, 0.0]

    inp.target_position[:] = [4.0, 5.0, 6.0]
    assert inp.target_position == [4.0, 5.0, 6.0]


def test_reassignment_types():
    inp = ruckig.InputParameter(3)

    # Reassign with list
    inp.target_position = [1.0, 2.0, 3.0]
    assert inp.target_position == [1.0, 2.0, 3.0]

    # Reassign with tuple
    inp.target_position = (4.0, 5.0, 6.0)
    assert inp.target_position == [4.0, 5.0, 6.0]

    # Reassign with numpy array
    inp.target_position = np.array([7.0, 8.0, 9.0])
    assert inp.target_position == [7.0, 8.0, 9.0]
    assert np.allclose(np.array(inp.target_position), [7.0, 8.0, 9.0])


def test_optional_vectors():
    inp = ruckig.InputParameter(3)
    assert inp.min_velocity is None
    assert inp.min_acceleration is None
    assert inp.per_section_minimum_duration is None

    inp.min_velocity = [-1.0, -2.0, -3.0]
    assert inp.min_velocity == [-1.0, -2.0, -3.0]
    inp.min_velocity[0] = -5.0
    assert inp.min_velocity == [-5.0, -2.0, -3.0]

    inp.min_velocity = None
    assert inp.min_velocity is None

    inp.min_acceleration = [-2.0, -3.0, -4.0]
    inp.min_acceleration[1] = -6.0
    assert inp.min_acceleration == [-2.0, -6.0, -4.0]

    inp.per_section_minimum_duration = [1.5, 2.5]
    inp.per_section_minimum_duration[0] = 3.5
    assert inp.per_section_minimum_duration == [3.5, 2.5]


def test_nested_vectors():
    inp = ruckig.InputParameter(3)
    inp.intermediate_positions = [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
    assert len(inp.intermediate_positions) == 2
    assert inp.intermediate_positions[0] == [1.0, 2.0, 3.0]

    # Modify nested element
    inp.intermediate_positions[0][1] = 9.9
    assert inp.intermediate_positions[0] == [1.0, 9.9, 3.0]
    assert inp.intermediate_positions[0][1] == 9.9

    inp.per_section_max_velocity = [[1.0, 2.0, 3.0]]
    assert inp.per_section_max_velocity[0] == [1.0, 2.0, 3.0]
    inp.per_section_max_velocity[0][0] = 5.0
    assert inp.per_section_max_velocity[0] == [5.0, 2.0, 3.0]


def test_enum_vectors():
    inp = ruckig.InputParameter(2)
    inp.per_dof_control_interface = [ruckig.ControlInterface.Position, ruckig.ControlInterface.Velocity]
    assert inp.per_dof_control_interface[0] == ruckig.ControlInterface.Position
    assert inp.per_dof_control_interface[1] == ruckig.ControlInterface.Velocity

    inp.per_dof_control_interface[1] = ruckig.ControlInterface.Position
    assert inp.per_dof_control_interface[1] == ruckig.ControlInterface.Position

    inp.per_dof_synchronization = [ruckig.Synchronization.Time, ruckig.Synchronization.Phase]
    inp.per_dof_synchronization[0] = ruckig.Synchronization.No
    assert inp.per_dof_synchronization[1] == ruckig.Synchronization.Phase
def test_result_enum_complete():
    expected = {
        "Working": 0,
        "Finished": 1,
        "Error": -1,
        "ErrorInvalidInput": -100,
        "ErrorTrajectoryDuration": -101,
        "ErrorPositionalLimits": -102,
        "ErrorZeroLimits": -104,
        "ErrorExecutionTimeCalculation": -110,
        "ErrorSynchronizationCalculation": -111,
        "ErrorInevitableLimitViolation": -112,
    }
    for name, value in expected.items():
        result = getattr(ruckig.Result, name)
        assert int(result) == value



def test_vector_container_methods():
    v = ruckig.VectorDouble([1.0, 2.0, 3.0])
    assert len(v) == 3
    assert bool(v)
    assert not bool(ruckig.VectorDouble())
    assert list(v) == [1.0, 2.0, 3.0]
    assert v[0] == 1.0
    assert v[-1] == 3.0
    assert 2.0 in v
    assert 99.0 not in v

    v.append(4.0)
    assert list(v) == [1.0, 2.0, 3.0, 4.0]
    assert v.pop() == 4.0
    assert list(v) == [1.0, 2.0, 3.0]

    v.extend([4.0, 5.0])
    assert list(v) == [1.0, 2.0, 3.0, 4.0, 5.0]


def test_end_to_end_trajectory():
    r = ruckig.Ruckig(3, 0.01)
    inp = ruckig.InputParameter(3)
    out = ruckig.OutputParameter(3)

    inp.current_position[0] = 0.0
    inp.current_position[1] = 0.0
    inp.current_position[2] = 0.5

    inp.target_position[0] = 5.0
    inp.target_position[1] = -2.0
    inp.target_position[2] = -3.5

    inp.max_velocity = [3.0, 1.0, 3.0]
    inp.max_acceleration = [3.0, 2.0, 1.0]
    inp.max_jerk = [4.0, 3.0, 2.0]

    traj = ruckig.Trajectory(3)
    res = r.calculate(inp, traj)
    assert res == ruckig.Result.Working or res == ruckig.Result.Finished
    assert traj.duration > 0.0
    assert len(traj.position_extrema) == 3

    p, v, a = traj.at_time(0.5)
    assert len(p) == 3
    assert len(v) == 3
    assert len(a) == 3

    # Update loop
    res = r.update(inp, out)
    assert res == ruckig.Result.Working
    assert len(out.new_position) == 3
    out.pass_to_input(inp)
    assert inp.current_position == out.new_position
