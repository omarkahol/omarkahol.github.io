export interface Publication {
  id: string;
  year: number;
  title: string;
  authors: string;
  venue: string;
  url?: string;
  bibtex: string;
}

export const publications: Publication[] = [
  {
    id: 'Kahol2026',
    year: 2026,
    title:
      'Surrogate-Based Strategies for Accelerated Bayesian Calibration of Computer Codes With Complete Maximum a Posteriori Estimation of Model Error',
    authors:
      'Omar Kahol, Olivier Le Maître, Pietro Marco Congedo, Enora Denimal Goy',
    venue: 'Journal of Mechanical Design, Vol. 148, Issue 9',
    url: 'https://dx.doi.org/10.1115/1.4071071',
    bibtex: `@article{Kahol2026,
  author = {Omar Kahol and Olivier Le Ma{\\^i}tre and Pietro Marco Congedo and Enora Denimal Goy},
  title = {Surrogate-Based Strategies for Accelerated Bayesian Calibration of Computer Codes With Complete Maximum a Posteriori Estimation of Model Error},
  journal = {Journal of Mechanical Design},
  volume = {148},
  issue = {9},
  month = {9},
  year = {2026},
  doi = {10.1115/1.4071071},
  url = {https://dx.doi.org/10.1115/1.4071071}
}`,
  },
  {
    id: 'Kahol2025',
    year: 2025,
    title:
      'Efficient treatment of the model error in the calibration of computer codes: The Complete Maximum a Posteriori method',
    authors:
      'Omar Kahol, Pietro Marco Congedo, Olivier Le Maître, Enora Denimal Goy',
    venue: 'International Journal for Uncertainty Quantification, Vol. 15, Issue 5, pp. 57–76',
    url: 'https://www.dl.begellhouse.com/journals/52034eb04b657aea,0f89605a55599e30,789bbfc0633c48ff.html',
    bibtex: `@article{Kahol2025,
  author = {Omar Kahol and Pietro Marco Congedo and Olivier Le Ma{\\^i}tre and Enora Denimal Goy},
  title = {Efficient treatment of the model error in the calibration of computer codes: The Complete Maximum a Posteriori method},
  journal = {International Journal for Uncertainty Quantification},
  volume = {15},
  issue = {5},
  pages = {57-76},
  year = {2025},
  doi = {10.1615/INT.J.UNCERTAINTYQUANTIFICATION.2025056317}
}`,
  },
  {
    id: 'Belan2024',
    year: 2024,
    title: 'Blade emitters for atmospheric ionic thrusters',
    authors: 'M. Belan, J. Baldo, Omar Kahol, D. Montenero',
    venue: 'Journal of Physics D: Applied Physics, Vol. 57, No. 19, 195201',
    url: 'https://dx.doi.org/10.1088/1361-6463/ad266a',
    bibtex: `@article{Belan_2024,
  author = {M Belan and J Baldo and Omar Kahol and D Montenero},
  title = {Blade emitters for atmospheric ionic thrusters},
  journal = {Journal of Physics D: Applied Physics},
  volume = {57},
  number = {19},
  pages = {195201},
  month = {feb},
  year = {2024},
  doi = {10.1088/1361-6463/ad266a}
}`,
  },
  {
    id: 'Kahol2023',
    year: 2023,
    title:
      'Scaling relations for the geometry of wire-to-airfoil atmospheric ionic thrusters',
    authors: 'Omar Kahol, Marco Belan, Mattia Pacchiani, Domenico Montenero',
    venue: 'Journal of Electrostatics, Vol. 123, 103815',
    url: 'https://www.sciencedirect.com/science/article/pii/S0304388623000244',
    bibtex: `@article{Kahol2023,
  author = {Omar Kahol and Marco Belan and Mattia Pacchiani and Domenico Montenero},
  title = {Scaling relations for the geometry of wire-to-airfoil atmospheric ionic thrusters},
  journal = {Journal of Electrostatics},
  volume = {123},
  pages = {103815},
  year = {2023},
  doi = {10.1016/j.elstat.2023.103815}
}`,
  },
  {
    id: 'Alba2020',
    year: 2020,
    title:
      'Design and test of autonomous scientific payloads for sounding balloons',
    authors:
      'C. Bettanini, P. Fiorentin, A. Dumitriu, E. Conte, F. Accatino, E. Cagnato, Omar Kahol, M. Ghedin, D. Celadin, N. Magro, M. Bedendo, A. Aboudan, G. Colombatti',
    venue: '2020 IEEE 7th International Workshop on Metrology for AeroSpace (MetroAeroSpace)',
    url: 'https://doi.org/10.1109/MetroAeroSpace48742.2020.9160172',
    bibtex: `@inproceedings{Alba,
  author = {Bettanini, C. and Fiorentin, P. and Dumitriu, A. and Conte E., E. and Accatino, F. and Cagnato, E. and Omar Kahol and Ghedin, M. and Celadin, D. and Magro, N. and Bedendo, M. and Aboudan, A. and Colombatti, G.},
  booktitle = {2020 IEEE 7th International Workshop on Metrology for AeroSpace (MetroAeroSpace)},
  title = {Design and test of autonomous scientific payloads for sounding balloons},
  year = {2020},
  doi = {10.1109/MetroAeroSpace48742.2020.9160172}
}`,
  },
];
