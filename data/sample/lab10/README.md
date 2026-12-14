# Cohorta simulată și evoluția unui marker în timp

Setul de date a fost generat pentru acest laborator și este distribuit sub [licența MIT a cursului](../../../LICENSE).

Datele provin integral din simulare. Fiecare dintre cei 120 de pacienți fictivi are o probă înregistrată în ziua 0. Unii pacienți au și o probă recoltată la control, în ziua 14. Încercăm să prezicem la vizita inițială răspunsul binar din ziua 56. Datele servesc exclusiv exercițiului de predicție. Ele nu permit estimarea efectului unui tratament sau luarea unor decizii clinice.

| Fișier | Ce conține |
|---|---|
| `patients.csv` | `patient_id` identifică pacientul, iar `site` indică centrul de recrutare. Fiecare dintre cele trei centre are câte 40 de pacienți. |
| `samples.csv` | `sample_id` identifică proba unui pacient la o anumită vizită. Pentru o probă înregistrată pot lipsi rezultatele unora dintre analize. |
| `splits.csv` | Repartizarea fixă a pacienților între antrenare și test. Înainte de filtrare, fiecare centru contribuie cu 28 de pacienți la antrenare și 12 la test. |
| `outcomes.csv` | Un răspuns `response` (0 sau 1) pentru fiecare pacient, înregistrat în ziua `endpoint_day` = 56. |
| `genotype.csv` | Patru variante genetice. Fiecare valoare indică numărul de copii ale alelei urmărite, 0, 1 sau 2. |
| `rna.csv` | Opt măsurători simulate ale expresiei ARN, în unități arbitrare. |
| `protein.csv` | Șase măsurători simulate ale abundenței proteinelor, în unități arbitrare. |
| `metabolite.csv` | Patru măsurători simulate ale abundenței metaboliților, în unități arbitrare. |
| `model_cohort.csv` | Predictorii din ziua 0 pentru cei 93 de pacienți cu date despre ARN și proteine. Etichetele și centrele sunt în tabele separate. |
| `reference_scores.csv` | Scorurile salvate pentru cele trei modele din prezentare, pe aceiași 27 de pacienți din test. În exercițiul 2 antrenați propriile modele. |
| `twin_visits.csv` | O serie separată de măsurători ale unui singur marker, la intervale de șapte zile. |

## Cum asociem măsurătorile cu pacienții

În fiecare tabel de analize, prima coloană este `sample_id`, iar rândurile sunt amestecate. Registrul probelor leagă fiecare probă de un pacient și de o vizită. Împărțirea în antrenare și test se face după `patient_id`, astfel încât toate măsurătorile aceluiași pacient să rămână în aceeași partiție.

Fiecare rând disponibil conține valori numerice finite. Când lipsește o analiză, lipsește întregul rând pentru proba respectivă. De exemplu, singura înregistrare din `protein.csv` pentru P002 corespunde zilei 14. În ziua 0, datele despre proteine pentru acest pacient erau indisponibile.

## Cum am simulat datele

Generatorul folosește valoarea `seed = 128` pentru date și pentru împărțirea pacienților. Două semnale simulate, unul pentru ARN și unul pentru proteine, influențează atât răspunsul din ziua 56, cât și o parte dintre predictorii din categoria respectivă. La măsurători se adaugă zgomot independent și diferențe sistematice între centre. Genotipurile și metaboliții ilustrează alte două tipuri de date, cu disponibilitate diferită.

În ziua 14, unele valori reflectă deja o schimbare asociată răspunsului simulat. Înlocuirea unei analize lipsă din ziua 0 cu una de la control ar introduce în predicție informații apărute ulterior. În plus, la unele centre lipsesc mai multe analize la vizita inițială. Rezultatele comparației depind atât de semnalele introduse în simulare, cât și de pacienții rămași după selecție.

## Cohorta comună și modelele de referință

În `model_cohort.csv`, fiecare rând reunește datele despre ARN și proteine din aceeași probă de la vizita inițială. Toate modelele folosesc aceiași 66 de pacienți la antrenare și 27 la test. Pentru scorurile de referință am folosit scikit-learn 1.5.2, cu standardizare pe datele de antrenare și regresie logistică cu regularizare L2, `max_iter=1000` și ceilalți parametri impliciți. ROC AUC folosește scorurile continue. Pentru acuratețea echilibrată, un scor de cel puțin 0,5 corespunde clasei 1.

Puteți regenera tabelele brute de la rădăcina repository-ului cu `python labs/10_integrative/tools/build_dataset.py --out data/work/yourhandle/regenerated`. Cohorta comună și scorurile de referință sunt furnizate separat.

## Actualizarea stării la fiecare vizită

Seria `TWIN_01` din `twin_visits.csv` începe cu valoarea 10 și este independentă de cohorta de mai sus. La fiecare pas, modelul prezice 0,8 din starea curentă. După măsurătoare, varianta cu actualizare adaugă la predicție 0,6 din diferența dintre valoarea observată și cea prezisă. Varianta fără actualizare folosește direct predicția ca stare pentru pasul următor. Comparați valorile absolute ale erorilor de predicție la vizitele 1–4, înaintea fiecărei corecții.
