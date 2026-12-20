"""Error handling of run_wind(), exercised without running the real solver.

Only the call that launches bin/relaxed_ae is replaced; every other subprocess (cp ...) is
real.  This makes every return code reachable in milliseconds and on machines where the
binary is unavailable or built for another platform.
"""
import pytest

import wind_ae.wrapper.relax_wrapper as rw


def _nr_error(message):
    """stderr exactly as written by nrerror() in ext/nrecipes/nrutil.c."""
    return f'Numerical Recipes run-time error...\n{message}\n...now exiting to system...\n'


# The only messages the outward integration (src/intode.c -> odeint + bsstep) can produce.
OUTWARD_INTEGRATION_ERRORS = ['step size underflow in bsstep',
                              'Step size too small in odeint',
                              'Too many steps in routine odeint']


class _FakeProcess:
    def __init__(self, stdout, stderr):
        self._stdout, self._stderr = stdout, stderr
        self.returncode = 0

    def communicate(self):
        return self._stdout, self._stderr

    def wait(self):
        return 0


@pytest.fixture
def fake_solver(monkeypatch):
    """Dict whose 'stderr' entry is what the fake solver prints; '' means success."""
    real_popen = rw.Popen
    state = {'stderr': ''}

    def popen(args, *a, **k):
        if isinstance(args, str) and args.endswith('relaxed_ae'):
            return _FakeProcess('', state['stderr'])
        return real_popen(args, *a, **k)

    monkeypatch.setattr(rw, 'Popen', popen)
    return state


def test_generic_solver_failure_returns_1(fresh_sim, fake_solver):
    fake_solver['stderr'] = 'Segmentation fault'
    assert fresh_sim.run_wind() == 1


def test_failed_run_keeps_the_previous_solution(fresh_sim, fake_solver):
    before = fresh_sim.windsoln
    fake_solver['stderr'] = 'Segmentation fault'
    fresh_sim.run_wind()
    assert fresh_sim.windsoln is before


def test_successful_run_reloads_the_solution_file(fresh_sim, fake_solver):
    before = fresh_sim.windsoln
    assert fresh_sim.run_wind() == 0
    assert fresh_sim.windsoln is not before
    assert fresh_sim.windsoln.Mdot == pytest.approx(before.Mdot, rel=1e-12)   # file unchanged by the fake
    assert fresh_sim.guess is fresh_sim.windsoln


@pytest.mark.parametrize('message', OUTWARD_INTEGRATION_ERRORS)
def test_outward_integration_failure_returns_4_and_reloads_the_relaxed_solution(fresh_sim, fake_solver, message):
    """The C code saves the converged relaxation before integrating outward (src/main.c), so a
    failure past the sonic point must return 4, reload that solution and leave outward integration
    switched on for a retry.  (In the previous version this branch called load_planet with a
    non-existent keyword and could never run.)"""
    before = fresh_sim.windsoln
    fake_solver['stderr'] = _nr_error(message)
    assert fresh_sim.run_wind() == 4
    assert fresh_sim.windsoln is not before
    assert fresh_sim.windsoln.Mdot == pytest.approx(before.Mdot, rel=1e-12)
    assert fresh_sim.windsoln.flags_tuple[0] == 1


def test_relaxation_failure_is_not_mistaken_for_an_integration_failure(fresh_sim, fake_solver):
    """A Numerical Recipes error from the relaxation (solvde) must return 1, not 4."""
    fake_solver['stderr'] = _nr_error('Too many iterations in solvde')
    assert fresh_sim.run_wind() == 1
