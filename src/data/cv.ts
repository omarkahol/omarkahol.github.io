export interface CVEntry {
  title: string;
  organization: string;
  location?: string;
  period: string;
  specialization?: string;
  highlights: string[];
}

export interface SkillGroup {
  category: string;
  items: string[];
}

export const experience: CVEntry[] = [
  {
    title: 'Research Engineer / Double PhD Candidate',
    organization: 'INRIA (Platon Team, École Polytechnique) & Politecnico di Milano',
    location: 'Palaiseau, France & Milan, Italy',
    period: '2023 – 2026',
    specialization: 'Applied Mathematics & Uncertainty Quantification (MSCA TRACES)',
    highlights: [
      'Developed the Complete Maximum a Posteriori (CMP) and surrogate-accelerated Bayesian calibration frameworks for quantifying model error in expensive physics simulators.',
      'Built high-performance C++ and Python numerical tooling for in-flight icing uncertainty quantification in collaboration with EURAC Research.',
      'Teaching Assistant for "Finite Element Analysis" at CNAM Paris.',
    ],
  },
  {
    title: 'Engineering & STEM Tutor',
    organization: 'GoStudent',
    period: '2021 – 2023',
    highlights: [
      'Delivered 1-on-1 technical instruction in mathematics, physics, and engineering fundamentals for university and high-school students.',
    ],
  },
  {
    title: 'HVAC Engineering Intern',
    organization: 'Vertiv',
    location: 'Padova, Italy',
    period: '2018 – 2019',
    highlights: [
      'Performed thermal and airflow calculations and system simulations for industrial HVAC equipment using internal engineering tools.',
    ],
  },
];

export const education: CVEntry[] = [
  {
    title: 'Double PhD in Applied Mathematics',
    organization: 'École Polytechnique (INRIA) & Politecnico di Milano',
    period: '2023 – 2026',
    specialization: 'MSCA Doctoral Network TRACES · Partner: EURAC Research',
    highlights: [
      'Uncertainty quantification, surrogate-accelerated Bayesian calibration, and model discrepancy estimation for aerospace CFD.',
    ],
  },
  {
    title: 'Alta Scuola Politecnica (Honours Programme)',
    organization: 'Politecnico di Milano & Politecnico di Torino',
    period: '2021 – 2023',
    specialization: 'XVII Cycle · Multidisciplinary Double Degree',
    highlights: [
      'Selected honours track focused on innovation management, decision-making, and multidisciplinary engineering.',
      'Capstone project REGIM: analysis, development, and testing of an electromagnetic regenerative shock absorber.',
    ],
  },
  {
    title: 'MSc in Aeronautical Engineering',
    organization: 'Politecnico di Milano',
    location: 'Milan, Italy',
    period: '2020 – 2023',
    specialization: 'Aerodynamics · Grade: 110/110 cum Laude',
    highlights: [
      'Thesis: "Scaling Relations for the Geometry of Wire-to-Airfoil Atmospheric Ionic Thrusters" (experimental & theoretical fluid dynamics).',
    ],
  },
  {
    title: 'BSc in Aerospace Engineering',
    organization: 'Università degli Studi di Padova',
    location: 'Padova, Italy',
    period: '2017 – 2020',
    specialization: 'Grade: 110/110 cum Laude',
    highlights: [
      'Thesis: "Parallel computing techniques for advective-diffusive problems".',
    ],
  },
];

export const skillGroups: SkillGroup[] = [
  {
    category: 'Simulation & CFD',
    items: [
      'OpenFOAM',
      'SU2',
      'Aerodynamics & EHD',
      'Finite Element & Finite Volume Methods',
      'Paraview & Scientific Visualization',
    ],
  },
  {
    category: 'ML, UQ & Applied Math',
    items: [
      'Bayesian Calibration & Model Error',
      'Gaussian Processes & Surrogate Modeling',
      'MCMC & Stochastic Calculus',
      'Neural Networks & Regression',
      'Optimization & Design of Experiments',
    ],
  },
  {
    category: 'Software Engineering',
    items: [
      'C++ (modern numerical solvers)',
      'Python (NumPy, SciPy, PyTorch)',
      'Parallel Computing (OpenMP / MPI)',
      'Git & Linux Workflows',
      'Reproducible Research Pipelines',
    ],
  },
  {
    category: 'Experimental & Hardware',
    items: [
      'SolidWorks CAD',
      '3D Printing & Rapid Prototyping',
      'Hot-Wire Anemometry & Force/Pressure Sensors',
      'Analog Electronics & Signal Conditioning',
      'Wind Tunnel & Sounding Balloon Payloads',
    ],
  },
];
