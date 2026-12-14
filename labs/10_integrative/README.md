# Laboratorul 10 · Genomică integrativă și gemeni digitali

**Bioinformatică și Genomică Funcțională**

> **Predare 2026–2027** · Păstrați soluțiile și PR-urile de evaluare în repository-ul vostru **privat**, partajat cu `bozdogalex`. Trimiteți în LMS linkul către PR și SHA-ul complet al commitului. [Ghid de predare](../../docs/git-workflow.md)

[Prezentarea](../../docs/presentations/10_integrative.pdf) · [Cerințe și barem](assignment.md) · [Dicționarul de date](../../data/sample/lab10/README.md)

Vrem să prezicem în ziua 0 cum va răspunde fiecare pacient în ziua 56. Cât câștigăm dacă, pe lângă expresia ARN, folosim și abundența proteinelor? Din cei 120 de pacienți simulați, doar o parte au ambele analize la vizita inițială. Întâi stabilim cine intră în comparație, apoi evaluăm trei modele pe aceiași pacienți. În ultima demonstrație, urmărim cum se schimbă predicția pentru vizita următoare când primim o măsurătoare nouă.

## Rulare în Codespaces

Deschideți un Codespace din repository-ul privat și rulați comenzile din rădăcina acestuia. Datele sunt incluse în `data/sample/lab10/`. Pentru rulare locală, folosiți Python 3.11 sau o versiune mai nouă și instalați dependențele cu `python -m pip install -r labs/10_integrative/requirements.txt`.

```bash
python labs/10_integrative/demo01_audit_assays.py
python labs/10_integrative/ex01_audit_assays.py --check-input
python labs/10_integrative/demo02_compare_models.py
python labs/10_integrative/ex02_compare_models.py --check-input
python labs/10_integrative/demo03_update_twin.py
```

| Fișier | Ce urmăriți |
|---|---|
| `demo01_audit_assays.py` | Comparați analizele pacientului P002 din ziua 0 și din ziua 14. Care erau disponibile la momentul predicției? |
| `ex01_audit_assays.py` | Verificați ce date există pentru fiecare dintre cele patru tipuri de analize și câți pacienți rămân din fiecare centru dacă cereți date despre ARN și proteine din ziua 0. |
| `demo02_compare_models.py` | Reproduceți în MLflow comparația din prezentare pe baza scorurilor salvate pentru cei 27 de pacienți din test. |
| `ex02_compare_models.py` | Antrenați trei modele, unul pe ARN, unul pe proteine și unul pe ambele tipuri de date. Cohorta comună este inclusă în laborator, deci puteți rula exercițiul independent de primul. |
| `demo03_update_twin.py` | Evaluați fiecare predicție înainte de a folosi măsurătoarea curentă pentru actualizarea stării modelului. |

Opțiunea `--check-input` validează datele fără a apela funcțiile pe care urmează să le completați. Copiați o singură dată cele două schelete, înlocuind `yourhandle` cu numele vostru de utilizator GitHub.

```bash
mkdir -p labs/10_integrative/submissions/yourhandle
cp labs/10_integrative/ex0*.py labs/10_integrative/submissions/yourhandle/
```

Completați secțiunile `TODO` în copii, apoi rulați soluțiile.

```bash
python labs/10_integrative/submissions/yourhandle/ex01_audit_assays.py
python labs/10_integrative/submissions/yourhandle/ex02_compare_models.py
```

În `outputs/integrative/`, primul exercițiu scrie `availability.csv` și `site_coverage.csv` în `ex01/`, iar al doilea scrie `metrics.csv` și `predictions.csv` în `ex02/`. Demonstrațiile 2 și 3 au directoare separate, `demo02/` și `demo03/`. Puteți schimba directorul de ieșire cu `--out`.

## Compararea rulărilor în MLflow

Demonstrația 2 și exercițiul 2 folosesc experimentul **BIOINF-Y4 Lab10** din directorul local `./mlruns`. Fiecare script afișează ID-ul rulării părinte. Într-un al doilea terminal, porniți interfața din rădăcina repository-ului.

```bash
mlflow ui --backend-store-uri ./mlruns --host 0.0.0.0 --port 5000
```

Dacă ați ales alt director cu `--tracking-dir`, folosiți aceeași cale pentru `--backend-store-uri`. În Codespaces, deschideți portul **5000** din fila **Ports** și păstrați vizibilitatea **Private**. Local, accesați [localhost:5000](http://localhost:5000).

În experiment, `demo02_frozen_scores` conține evaluarea scorurilor de referință, iar `exercise02` conține rezultatele modelelor antrenate de voi. Extindeți rularea `exercise02` pentru a compara `rna_only`, `protein_only` și `combined`. Fiecare rulare copil conține lista predictorilor, ROC AUC și acuratețea echilibrată. În rularea părinte găsiți împărțirea pacienților între antrenare și test în `split_manifest.json`, precum și cele două tabele CSV.
