import numpy as np
import pytest

from ardor.ULTRASAT.Cost_Function import cost_function


@pytest.mark.parametrize(('center', 'radius', 'resolution'), [
    ((359., 20.), 8.05, 9), ((1., -20.), 8.05, 9),
    ((180., 89.), 8.05, 11), ((0., -89.), 8.05, 11),
    ((180., 0.), 8.05, 0),
])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_cvz_reuses_circular_position_without_changing_outline(center, radius, resolution, dtype, monkeypatch):
    import ast
    import inspect
    from unittest.mock import Mock
    import ardor.ULTRASAT.Cost_Function as module
    from tdpy.dynamics import circular_position

    tree = ast.parse(inspect.getsource(module.CVZ))
    loop = next(node for node in ast.walk(tree) if isinstance(node, ast.For)
                and isinstance(node.target, ast.Name) and node.target.id == 'theta')
    loop.body[:3] = ast.parse('new_RA = RA + np.cos(theta)*radius\n'
                              'new_DEC = DEC + np.sin(theta)*radius').body
    namespace = dict(module.__dict__)
    exec(compile(ast.fix_missing_locations(tree), '<previous CVZ>', 'exec'), namespace)
    arguments = (dtype(center[0]), dtype(center[1]), dtype(radius), resolution)
    with np.errstate(invalid='ignore'):
        expected = namespace['CVZ'](*arguments)
    assert module.circular_position is circular_position
    shared = Mock(wraps=circular_position)
    monkeypatch.setattr(module, 'circular_position', shared)
    with np.errstate(invalid='ignore'):
        actual = module.CVZ(*arguments)
    for value, reference in zip(actual, expected):
        np.testing.assert_equal(value, reference)
        assert type(value) is type(reference)
        if isinstance(value, np.ndarray):
            assert value.dtype == reference.dtype
    assert shared.call_count == resolution
    assert all(call.args[0] is arguments[2] and call.kwargs == {'angle_first': True}
               for call in shared.call_args_list)


@pytest.mark.parametrize(
    "center, target, radius",
    [
        ((1.0, 0.0), (359.0, 0.0), 3.0),
        ((359.0, 0.0), (1.0, 0.0), 3.0),
        ((0.0, 80.0), (10.0, 80.0), 7.0),
        ((0.0, -80.0), (10.0, -80.0), 7.0),
        ((0.0, 90.0), (180.0, 89.0), 7.0),
        ((0.0, -90.0), (180.0, -89.0), 7.0),
    ],
)
def test_cost_function_uses_spherical_field_membership(center, target, radius):
    assert cost_function(*center, radius, [target[0]], [target[1]]) == 1


def test_cost_function_preserves_strict_boundary_weight_and_empty_result():
    assert cost_function(0.0, 0.0, 7.0, [7.0], [0.0]) == 0
    assert cost_function(0.0, 0.0, 7.0, [0.0, 7.0], [0.0, 0.0], target_weight=2) == 2
    assert cost_function(0.0, 0.0, 7.0, [], []) == 0