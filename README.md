# Antibody Sequence Pipeline

항체 서열의 물성을 계산하고, 기존 주석에 따라 CDR·FR의 위치와 서열을 정리하는 Python 명령줄 도구입니다. 필요하면 기존 구조 파일의 잔기 번호에 연결할 수 있습니다. CDR 경계, 구조 또는 항원 결합은 예측하지 않습니다.

## 설치

**Python 3.10 이상**이 필요합니다. 이 README와 `.py` 파일이 있는 폴더에서 터미널을 여세요.

Windows에서 `python` 명령이 인식되지 않으면, 아래 모든 명령의 `python`을 `py`로 바꿔 실행하세요. 설치와 실행에는 같은 Python 환경을 사용하세요.

```sh
python --version
python -m pip install -r requirements.txt
python -c "import Bio; print(Bio.__version__)"
```

`requirements.txt`를 설치하면 Stage 1·3에 필요한 **Biopython 1.84 이상, 2 미만**도 함께 설치됩니다.

비교표 외에 PNG도 만들려면 `python -m pip install -r requirements-viz.txt`를 추가로 실행합니다.

## 가상 예제로 실행

`DEMO1`과 `examples/synthetic.pdb`는 동작 확인용 가상 자료이며 실제 PDB/SAbDab 레코드가 아닙니다. `DEMO` 역시 실제 주석 표준이 아닙니다.

```sh
python import_sabdab.py examples/synthetic_summary.csv DEMO1 demo_input --scheme DEMO
python stage1_properties.py demo_input/sequences.csv demo_properties.csv
python stage2_regions.py demo_properties.csv demo_input/annotations.csv demo_regions.csv
python stage3_structure.py demo_regions.csv examples/synthetic.pdb demo_mapping.csv --sample DEMO1 --heavy-chain H --light-chain L
python visualize_regions.py demo_report demo_regions.csv --table-only
```

정상 결과: **서열 2행 → 구간 16행 → 구조 매핑 28행**. `demo_report/cdr_comparison.csv`에는 CDR 6행이 들어갑니다. 중쇄는 `DE`, `HI`, `MN`, 경쇄는 `TV`, `AC`, `FG`입니다.

Stage 1은 입력 서열의 길이·조성·이론적 분자량·등전점·평균 소수성을 계산합니다. Stage 2는 사슬당 `VARIABLE` 1행, CDR 3행, FR 4행을 저장합니다. Stage 3은 선택 사항이며, 비교표·그림에는 **Stage 2 결과**를 사용합니다. 여러 표본을 비교하려면 같은 주석 기준의 구간 CSV를 명령 뒤에 추가합니다. PNG를 만들려면 새 출력 폴더를 지정하고 `--table-only`를 빼세요.

## 내 데이터로 실행

### 요약 CSV 변환

UTF-8 쉼표 구분 CSV에 다음 열이 필요합니다.

| 구분 | 열 이름 |
| --- | --- |
| 구조 ID | `PDB` 또는 `PDB_ID` |
| 중쇄 | `Hchain`, `VH`, `CDR-H1`, `CDR-H2`, `CDR-H3` |
| 경쇄 | `Lchain`, `VL`, `CDR-L1`, `CDR-L2`, `CDR-L3` |

변환기의 두 번째 인자에는 파일명이 아닌 **해당 ID 열의 값**을 넣으세요. 후보가 여러 행이면 `--instance` 또는 `--heavy-chain`·`--light-chain`으로 좁힙니다. `--scheme`에는 원자료에서 확인한 주석 기준을 적습니다. 이 옵션은 라벨을 기록할 뿐 주석 기준을 변환하지 않습니다. `--sample`은 출력에 사용할 표본 이름을 바꿉니다.

예를 들어 CSV 파일명이 `summary_3HFM.csv`이고 원본 ID가 `pdb_00003hfm`이며, 원자료에서 IMGT 기준임을 확인했다면 다음과 같이 실행합니다.

```sh
python import_sabdab.py summary_3HFM.csv pdb_00003hfm inputs_3HFM --scheme IMGT --sample 3HFM
python stage1_properties.py inputs_3HFM/sequences.csv 3HFM_properties.csv
python stage2_regions.py 3HFM_properties.csv inputs_3HFM/annotations.csv 3HFM_regions.csv
```

`summary_3HFM.csv`는 직접 준비할 파일, `pdb_00003hfm`은 CSV에 적힌 검색 값, `3HFM`은 결과에 기록할 표본 이름입니다. 이 명령은 실제 자료의 입력 방식 예시이며, 이 배포에서 3HFM 전 과정을 검증했다는 뜻은 아닙니다.

### 직접 입력

```sh
python make_template.py manual_input --sample MY_SAMPLE --chain heavy
```

`sequences.csv`에 서열을 채우세요. 중쇄·경쇄를 모두 입력할 때는 `--chain both`를 사용합니다.

- `region`: 가변 영역은 `variable`, 전체 사슬은 `full`, 일부 구간은 `fragment`.
- `input_type`: 아미노산은 `aa`로 두고 `frame`을 비웁니다. DNA를 입력할 때는 `dna`와 읽기 틀 `1`~`3`을 지정합니다. 읽기 틀 적용 뒤 길이는 3의 배수여야 합니다.
- 물성만 계산하려면 `sequences.csv`로 Stage 1만 실행합니다.
- 구간을 추출하려면 `annotations.csv`에 사슬별 `VARIABLE`, `CDR1`, `CDR2`, `CDR3`의 좌표와 `scheme`, `source`를 채웁니다. 좌표는 **입력 아미노산 서열의 첫 잔기를 1로 세고 양 끝을 포함**합니다. IMGT나 PDB 잔기 번호를 그대로 쓰지 않습니다.
- FR은 비어 있는 행을 두는 대신 **행 자체를 생략**하면 자동 계산됩니다. 직접 넣은 FR은 덮어쓰지 않고 검증합니다. `expected_sequence`는 선택 항목이며 채우면 잘라낸 서열과 대조합니다. 주석이 없는 사슬은 Stage 2에서 건너뜁니다.

### 구조 매핑과 오류 확인

Stage 3에는 `.pdb`, `.cif` 또는 `.mmcif` 파일과 Stage 2 CSV를 사용합니다. `--sample`은 CSV의 `sample_id`, 사슬 옵션은 **구조 파일의 저자 사슬 ID**입니다. 좌표가 있는 구조 서열에서 입력 가변 영역이 정확히 한 번 일치해야 합니다. 사슬 ID·누락 잔기·서열 차이 때문에 실패하면 입력을 확인하거나 Stage 2 결과만 사용하세요.

기존 출력 파일·폴더는 덮어쓰지 않습니다. 다시 실행할 때는 새 경로를 지정하세요. 각 명령의 인자는 `python 스크립트.py --help`로 확인할 수 있습니다.

## 자주 겪는 오류

| 메시지 또는 증상 | 확인할 것 |
| --- | --- |
| `0행 일치` | 두 번째 인자가 CSV 파일명이 아닌 `PDB` 또는 `PDB_ID` 열의 실제 값인지 확인하세요. `3HFM`과 `pdb_00003hfm`은 다른 검색 값입니다. |
| `정상 Stage 2 구간 8개가 필요합니다` | Stage 3에 Stage 2 결과를 넣었는지, `--sample`이 CSV의 `sample_id`와 일치하는지 확인하세요. |
| `구조 사슬 … 없음` | 입력 구조 파일의 저자 사슬 ID를 확인하세요. 가상 예제의 `H`, `L`을 다른 구조에 그대로 적용하지 마세요. |
| Windows 앱 제어가 `ccealign`을 차단 | Biopython이 설치되어 있어도 Windows가 `Bio.PDB`의 구성 파일 로딩을 차단할 수 있습니다. 단순 미설치와는 다릅니다. 구조 매핑은 건너뛰고 Stage 2 결과로 비교표를 만들 수 있습니다. |
| `File exists` | 기존 파일이나 폴더는 덮어쓰지 않습니다. 새 출력 이름으로 실행하세요. |

## 테스트와 예제 자료

```sh
python -m unittest -v test_pipeline
```

`examples/public_sequences.csv`는 공개 구조 9건에서 가져온 Stage 1용 입력이며, 출처는 `examples/public_sources.csv`에 있습니다. 이 CSV만으로 Stage 2·3을 실행할 수는 없습니다. 실제 자료에는 별도의 구간 주석과 구조 파일이 필요합니다.
