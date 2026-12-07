# Laboratorul 9 · Repoziționarea medicamentelor

**Bioinformatică și Genomică Funcțională**

> **Predare 2026–2027:** toate soluțiile și PR-urile de evaluare rămân în repository-ul vostru **privat**, partajat cu `bozdogalex`. Trimiteți linkul PR și commit SHA în LMS. [Ghid de predare](../../docs/git-workflow.md).

[Prezentarea](../../docs/presentations/09_repurposing.pdf) · [Cerințe și barem](assignment.md)

În acest laborator comparăm două moduri de a ordona medicamentele candidate pentru o boală. Primul folosește distanțele dintre țintele medicamentului și proteinele asociate bolii. Al doilea combină distanța cu numărul de ținte și cu adnotările de căi biologice. Ambele metode lucrează pe același [set de date simulat](data/README.md).

## Rulare în Codespaces

Deschideți un Codespace din repository-ul privat al cursului. După ce pornește mediul, rulați comenzile din rădăcina repository-ului. Demonstrațiile folosesc datele incluse în laborator și pot rula fără acces la internet.

```bash
python labs/09_repurposing/demo01_network.py
python labs/09_repurposing/demo02_compare_rankings.py
python labs/09_repurposing/ex01_network_ranking.py --check-input
python labs/09_repurposing/ex02_ml_ranking.py --check-input
```

Pentru rulare locală în afara mediului de curs, activați un mediu Python 3.11 sau mai nou și instalați dependențele cu `python -m pip install -r labs/09_repurposing/requirements.txt`.

| Fișier | Ce faceți cu el |
|---|---|
| `demo01_network.py` | Urmăriți drumurile din graf pentru două medicamente la aceeași distanță de modulul bolii. Enumerați exact seturile de ținte care au gradele potrivite și comparați distanța fiecărui medicament cu distribuția sa de referință. |
| `ex01_network_ranking.py` | Completați calculul distanței și eșantionarea pentru distribuția de referință pe graful complet. |
| `demo02_compare_rankings.py` | Reconstruiți clasamentele din scorurile de referință salvate și verificați câte asocieri cunoscute apar în primele cinci poziții. |
| `ex02_ml_ranking.py` | Antrenați și evaluați propriile modele pe partiția fixă, apoi comparați rezultatele în MLflow. Puteți rula acest exercițiu independent de primul. |

Comenzile cu `--check-input` validează datele înainte de a apela funcțiile marcate cu `TODO`. Pentru predare, copiați cele două schelete în `labs/09_repurposing/submissions/<handle>/` și completați copiile. Înlocuiți `yourhandle` cu handle-ul vostru:

```bash
mkdir -p labs/09_repurposing/submissions/yourhandle
cp labs/09_repurposing/ex0*.py labs/09_repurposing/submissions/yourhandle/
python labs/09_repurposing/submissions/yourhandle/ex01_network_ranking.py --disease D03 --replicates 500 --seed 42
python labs/09_repurposing/submissions/yourhandle/ex02_ml_ranking.py
```

Cu setările implicite, rezultatele primului exercițiu sunt în `outputs/ex01/network_ranking.csv` și `outputs/ex01/network_paths.csv`. Al doilea scrie `metrics.csv` și `rankings.csv` în `outputs/ex02/`, iar demonstrația scrie tabelele ei în `outputs/demo02/`. Puteți schimba directorul de ieșire cu `--out`.

## Compararea rulărilor în MLflow

Demo 2 înregistrează rezultatele obținute din scorurile salvate. Exercițiul 2 înregistrează rezultatele modelelor pe care le antrenați voi. Ambele folosesc directorul local `./mlruns` și experimentul **BIOINF-Y4 Lab09**. Scripturile afișează ID-ul rulării părinte. Dacă folosiți `--tracking-dir`, porniți interfața din același director și indicați acel depozit.

Într-un al doilea terminal, din rădăcina repository-ului, porniți interfața:

```bash
mlflow ui --backend-store-uri ./mlruns --host 0.0.0.0 --port 5000
```

În Codespaces, deschideți portul **5000** din fila **Ports** și păstrați vizibilitatea **Private**. La rularea locală, deschideți [localhost:5000](http://localhost:5000). În experiment, găsiți rularea părinte `exercise02`. Comparați `macro_recall_at5` și valorile pe boli în cele trei rulări copil. Rularea părinte conține lista bolilor din fiecare partiție și cele două tabele CSV.
