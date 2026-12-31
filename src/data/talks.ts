export interface Talk {
  title: string;
  event: string;
  location: string;
  date: string;
  slidesUrl?: string;
}

export const talks: Talk[] = [
  {
    title:
      'Efficient Treatment of Model Error in Bayesian Calibration via the Complete Maximum a Posteriori Method',
    event: 'UNCECOMP 2025 — ECCOMAS Thematic Conference on Uncertainty Quantification in Computational Sciences and Engineering',
    location: 'Rhodes, Greece',
    date: '2025',
  },
];
