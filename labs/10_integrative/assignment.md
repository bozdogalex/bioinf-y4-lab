# Tema 10 · Compararea modelelor pe o cohortă comună

> **Predare 2026–2027** · Păstrați soluțiile și PR-urile de evaluare în repository-ul vostru **privat**, partajat cu `bozdogalex`. Trimiteți în LMS linkul către PR și SHA-ul complet al commitului. [Ghid de predare](../../docs/git-workflow.md)

Folosiți [datele simulate](../../data/sample/lab10/README.md) și completați cele două schelete conform [instrucțiunilor de rulare](README.md). Faceți predicția în ziua 0, iar răspunsul pe care încercați să îl anticipați este o variabilă binară înregistrată în ziua 56.

## Exercițiul 1 · Ce date avem la vizita inițială?

Completați cele trei funcții din copia fișierului `ex01_audit_assays.py`.

1. În `align_to_baseline`, uniți fiecare tabel de analize cu registrul probelor pe `sample_id`. Selectați vizita inițială (`baseline`) înainte de a grupa datele pe pacienți. Păstrați identificatorii pacientului și ai probei, împreună cu predictorii originali. Tabelele conțin probe diferite, în ordine aleatoare.
2. În `build_availability`, păstrați toți cei 120 de pacienți. Adăugați câte o coloană booleană pentru fiecare tip de analiză și încă una, `rna_protein`, care arată dacă avem date atât despre ARN, cât și despre proteine în ziua 0.
3. În `summarize_sites`, raportați pentru fiecare centru numărul total de pacienți, numărul celor cu date pentru fiecare dintre cele patru analize și numărul celor cu ambele analize necesare comparației. Calculați ponderea acestora din urmă în totalul pacienților înregistrați la centru înainte de filtrare.

Explicați de ce P002 rămâne în afara cohortei comune și cum s-ar putea schimba performanța aparentă a modelului dacă ați folosi rezultatul de la control. Comparați două centre după proporția pacienților păstrați. Pentru ce grup de pacienți spune mai puțin scorul de pe setul de test și de ce?

## Exercițiul 2 · Cât câștigăm prin integrarea timpurie?

Completați copia fișierului `ex02_compare_models.py`. Folosiți cohorta comună din `model_cohort.csv`.

1. În `fit_model`, includeți `StandardScaler` urmat de `LogisticRegression(max_iter=1000)` în același pipeline. Ajustați ambele etape exclusiv pe datele de antrenare. În `positive_scores`, returnați scorul continuu al clasei 1 pentru fiecare pacient, în ordinea rândurilor din test.
2. În `compare_models`, antrenați câte un model nou pentru fiecare listă de predictori din `MODELS`. Păstrați aceeași împărțire a pacienților între antrenare și test pentru toate cele trei modele. Pentru integrarea timpurie, reuniți pe același rând măsurătorile de expresie ARN și de abundență a proteinelor pentru fiecare pacient. Excludeți din predictori centrul, identificatorii, partiția și răspunsul. Funcția `evaluate` calculează ROC AUC pe scorurile continue și acuratețea echilibrată după aplicarea pragului fix de 0,5.
3. În [MLflow](README.md#compararea-rulărilor-în-mlflow), deschideți rularea `exercise02` din experimentul **BIOINF-Y4 Lab10**. Notați ID-ul rulării părinte, numărul de pacienți din fiecare partiție și cele două valori obținute de fiecare model. Verificați în `predictions.csv` că fiecare pacient din test apare o singură dată pentru fiecare model. Alegeți un pacient pentru care modelele prezic clase diferite. Folosiți scorurile și pragul pentru a explica de unde apare diferența și ce puteți deduce din ea.

Ce s-ar schimba în interpretarea comparației dacă fiecare model ar fi evaluat pe alți pacienți? Dați un motiv pentru care modelul combinat ar putea obține alt rezultat la un centru nou, chiar dacă și acolo ați selecta doar pacienți cu ambele analize.

## Opțional · Când influențează o măsurătoare nouă predicția?

Rulați `demo03_update_twin.py`. Folosiți predicțiile de la vizitele 1 și 2 pentru a arăta când se vede efectul primei corecții. Copiați directorul `data/sample/lab10` într-un spațiu de lucru separat, de exemplu `data/work/yourhandle/lab10`. În copia fișierului `twin_visits.csv`, modificați valoarea markerului de la vizita 2 din 11 în 16. Rulați din nou demonstrația pe copie, cu un director separat pentru rezultate.

```bash
python labs/10_integrative/demo03_update_twin.py --data data/work/yourhandle/lab10 --out outputs/integrative/varianta
```

Comparați fișierele `visit_forecasts.csv` din cele două rulări. Verificați dacă predicțiile pentru vizita 2 rămân identice între rulări și care dintre cele două predicții se schimbă la vizita 3. De ce ar fi incorect să calculați eroarea pentru vizita 2 folosind o predicție făcută după ce modelul a primit măsurătoarea de la acea vizită?

## Predare

În `labs/10_integrative/submissions/<handle>/`, adăugați cele două scripturi completate și un raport scurt în Markdown cu tabelul pe centre, comparația modelelor, ID-ul rulării părinte din MLflow și interpretările cerute. Includeți comenzile necesare pentru reproducerea rezultatelor. Păstrați local fișierele generate și directorul `mlruns/`. Completați lista de verificare din PR.

Dacă ați folosit instrumente de IA, precizați în raport la ce au contribuit și cum ați verificat rezultatul. Consultați [politica de atribuire a cursului](../../docs/policies.md).

| Criteriu | Puncte |
|---|---:|
| Asocierea corectă a analizelor cu proba și vizita inițială | 2 |
| Disponibilitatea analizelor pe centre și selecția cohortei comune | 2 |
| Interpretarea datelor lipsă și a exemplului cu vizita de control | 1 |
| Preprocesarea exclusiv pe setul de antrenare și scoruri valide pentru toate cele trei modele | 2 |
| Compararea pe aceiași pacienți din test și documentarea rezultatelor în MLflow | 2 |
| Interpretarea comparației și a limitelor ei | 1 |
