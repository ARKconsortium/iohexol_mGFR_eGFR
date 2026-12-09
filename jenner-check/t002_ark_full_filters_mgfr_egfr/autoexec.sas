/* cap input rows for the captured run */
options obs=100;

/* no ODS graphics files for the per-participant PROC MIXED fits */
ods graphics off;

/* sample rows from arkinput.csv and sumcreat.csv, standing in for the mydata library */
libname mydata '.';

data mydata.ARKinput;
	infile datalines;
	length sex $6 country $2;
	input idno sex $ age height weight creat t1_iohexol t2_iohexol t3_iohexol t4_iohexol ioh_weight t1 t2 t3 t4 country $ cystatin;
	datalines;
1 Female 48 162.4 78 93.9 343.18 141.21 109.73 72.93 6.99 6 120 180 244 UG 1.17
3 Male 68 156.2 53 67.3 300.1 117.23 74.32 59.32 6.94 8 122 182 240 UG 0.63
7 Female 49 145.9 48 76.4 436.55 138.11 113.26 99.59 . 6 121 180 240 UG 0.43
183 Male 68 151 44 63.1 1261.36 135.35 84.09 . 7.1 . . . . UG 0.72
1020 Female 40 167 130 55 229.87 85.29 45.65 42.53 7.09 7 127 187 250 SA 1
1026 Male 82 170 95.3 132 315.21 132.08 130.95 105.8 6.85 5 127 193 253 SA 1.63
1674 Male 36 166.5 49.2 60 496.21 147.91 100.35 73.42 7.2 5 120 180 240 ML 0.92
1678 Female 61 155.4 66.1 76.77999878 357.35 154.11 122.31 92.71 7.33 5 120 180 240 ML 1.26
;
run;

data mydata.sumcreat;
	length country $2 sex $6;
	input country $ sex $ popcreat_n popcreat_mean popcreat_median popcreat_mean_mg_dL popcreat_median_mg_dL;
	datalines;
ML Female 1693 67.86767277 67.29 0.7669047023 0.760377
ML Male 1542 84.185590143 84.29 0.9512971686 0.952477
SA Female 269 63.925687732 64.29 0.7223602714 0.726477
SA Male 337 81.153501484 81.29 0.9170345668 0.918577
UG Female 2111 59.871151113 59 0.6765440076 0.6667
UG Male 1585 72.747003155 72 0.8220411356 0.8136
;
run;
