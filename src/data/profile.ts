export const profile = {
  name: 'Omar Kahol',
  role: 'Omar Kahol, PhD',
  availability: 'Open to full-time engineering roles &consulting',
  headline:
    'I specialize in building physics-based simulations, surrogate models, and high-performance C++/Python tools for complex engineering systems.',
  subheadline:
    'Double PhD graduate in Applied Mathematics & Aerospace Engineering (École Polytechnique & Politecnico di Milano), I work at the intersection of classical engineering (numerical methods & experimental techniques) and modern machine learning (Bayesian calibration, surrogate modeling, and uncertainty quantification).',
  email: 'omar.kahol@yahoo.com',
  github: 'https://github.com/omarkahol',
  linkedin: 'https://www.linkedin.com/in/omar-kahol',
  orcid: 'https://orcid.org/0000-0001-5894-0722',
  location: 'Paris, France / Milan, Italy',
  aboutParagraphs: [
    'My work sits at the intersection of classical engineering (computational and experimental techniques) and modern machine learning (surrogate modeling, Bayesian calibration, and uncertainty quantification).',
    'I completed a double PhD in Applied Mathematics between INRIA (Platon Team, École Polytechnique) and Politecnico di Milano within the Marie Skłodowska-Curie Actions network TRACES, following an MSc in Aeronautical Engineering (110 cum Laude) and the Alta Scuola Politecnica honours program.',
    'Outside of simulation and code, I am an avid hiker from Friuli, Italy, and co-founded Rando Cité Paris in 2024 to organize free weekend hikes around Île-de-France.',
  ],
  capabilities: [
    {
      title: 'CFD & Physical Modeling',
      description:
        'Aerodynamics, electrohydrodynamics, and multi-physics simulation workflows using OpenFOAM, SU2, and custom numerical solvers.',
      tags: ['OpenFOAM', 'SU2', 'Aerodynamics', 'EHD'],
    },
    {
      title: 'Surrogate Modeling & UQ',
      description:
        'Bayesian calibration of computer codes, model error estimation, Gaussian processes, and active design of experiments to accelerate expensive simulations.',
      tags: ['Bayesian UQ', 'Gaussian Processes', 'MCMC', 'Calibration'],
    },
    {
      title: 'Scientific Software Engineering',
      description:
        'High-performance C++ and Python numerical libraries, parallel PDE solvers, and reproducible simulation pipelines.',
      tags: ['C++', 'Python', 'HPC / MPI', 'Numerical Methods'],
    },
    {
      title: 'Experimental & Prototyping Systems',
      description:
        'End-to-end benchtop validation: SolidWorks CAD, 3D printing, force/pressure/hot-wire instrumentation, and signal conditioning.',
      tags: ['SolidWorks', '3D Printing', 'Instrumentation', 'Testing'],
    },
  ],
} as const;
