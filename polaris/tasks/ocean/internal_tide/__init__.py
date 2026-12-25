import os

from polaris import Task as Task
from polaris.config import PolarisConfigParser as PolarisConfigParser
from polaris.tasks.ocean.internal_tide.analysis import Analysis as Analysis
from polaris.tasks.ocean.internal_tide.forward import Forward as Forward
from polaris.tasks.ocean.internal_tide.init import Init as Init


def add_internal_tide_tasks(component):
    """
    Add the internal tide tasks, one for each time integrator, following the
    2-D internal tide test case of Marsaleix et al. (2008)
    doi:10.1016/j.ocemod.2007.07.005 and Demange et al. (2019)
    doi:10.1016/j.jcp.2019.108875

    component : polaris.tasks.ocean.Ocean
        the ocean component that the tasks will be added to
    """
    group_dir = 'planar/internal_tide'
    config_filename = 'internal_tide.cfg'
    config = PolarisConfigParser(
        filepath=os.path.join(component.name, group_dir, config_filename)
    )
    config.add_from_package('polaris.ocean.eos', 'linear.cfg')
    config.add_from_package(
        'polaris.tasks.ocean.internal_tide', config_filename
    )

    init = Init(component=component, indir=group_dir)
    init.set_shared_config(config, link=config_filename)

    for time_integrator in ['rk4', 'split_explicit']:
        task = InternalTide(
            component=component,
            indir=group_dir,
            init=init,
            time_integrator=time_integrator,
        )
        task.set_shared_config(config, link=config_filename)
        component.add_task(task)


class InternalTide(Task):
    """
    An internal tide task creates the mesh and initial condition, runs the
    model forward for 12 days with one time integrator and plots the total
    barotropic mechanical energy
    """

    def __init__(self, component, indir, init, time_integrator):
        """
        Create the task

        Parameters
        ----------
        component : polaris.tasks.ocean.Ocean
            The ocean component that this task belongs to

        indir : str
            The directory the task is in, to which the time integrator will be
            appended

        init : polaris.tasks.ocean.internal_tide.init.Init
            The shared step that creates the initial state

        time_integrator : str
            The time integrator, ``'rk4'`` or ``'split_explicit'``
        """
        super().__init__(
            component=component, name=time_integrator, indir=indir
        )

        self.add_step(init, symlink='init')

        forward = Forward(
            component=component,
            init=init,
            time_integrator=time_integrator,
            indir=self.subdir,
        )
        self.add_step(forward)

        self.add_step(
            Analysis(
                component=component,
                init=init,
                forward=forward,
                indir=self.subdir,
            )
        )
