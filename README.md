# Antibody Sequence Pipeline

항체의 중쇄·경쇄 서열 특성을 계산하고, **제공된 구간 주석**을 이용해 CDR과 프레임워크를 추출한 뒤, **기존 PDB 구조**의 잔기 번호에 연결하는 학습용 Python 프로젝트입니다. CDR 경계를 자동으로 찾거나 구조·항원·결합 강도를 예측하지 않습니다. 동봉 예제와 테스트는 가상 데이터에 기반합니다.

## 빠른 실행

Python 3 표준 라이브러리만 사용합니다. 저장소 파일을 내려받고 `README.md`가 있는 폴더에서 실행하세요. Windows에서 `python`이 인식되지 않으면 `py`를 사용하세요.

```bash
python run_pipeline.py example_regions_input.csv example_annotations.csv example_structure.pdb demo_results --sample-id demo_pair --heavy-chain H --light-chain L
python -m unittest -v
```

| `demo_results` 안의 파일 | 한 행이 나타내는 것 | 예제 행 수 |
|---|---|---:|
| `01_properties.csv` | 입력 사슬 하나: 서열, 길이, 조성, 이론적 분자량·pI·평균 소수성 | 2 |
| `02_regions.csv` | 구간 하나: 가변 영역·CDR·프레임워크의 위치, 서열, 주석 출처 | 16 |
| `03_structure_map.csv` | 잔기 하나: 입력 서열 위치와 PDB 사슬·잔기 번호의 대응 | 28 |

`example_`으로 시작하는 입력과 출력은 재현용 예제·테스트 기준입니다. `demo_results`는 출력할 **새 폴더**입니다. 재실행할 때는 폴더 이름을 바꾸세요.

## 내 데이터 준비

```bash
python create_input_templates.py my_inputs --sample-id my_sample
```

`my_inputs` 아래에 `sequences.csv`와 `annotations.csv`가 생성됩니다. 한 사슬만 준비하려면 `--chains heavy` 또는 `--chains light`를 추가하세요. 생성기는 열과 기본 행만 만들며 실제 서열과 구간 경계는 직접 채워야 합니다.

### `sequences.csv` — 한 행에 한 사슬

쉼표로 구분한 UTF-8 CSV를 사용하세요. 같은 항체의 두 사슬에는 같은 `sample_id`를 쓰되 각 행의 `chain`을 `heavy`, `light`로 구분하세요.

```csv
sample_id,chain,region,input_type,frame,sequence
```

- `region`: 입력이 전체 사슬이면 `full`, 가변 영역만이면 `variable`, 일부 조각이면 `fragment`. Stage 2에는 필요한 가변 영역 전체가 입력에 있어야 합니다.
- `input_type`, `frame`: 아미노산은 `aa`와 빈 `frame`, 정방향 코딩 DNA는 `dna`와 `1`, `2`, `3` 중 하나를 사용합니다. DNA는 사용할 읽는 틀이 알려져 있어야 하며 역상보 탐색이나 인트론 제거는 하지 않습니다.
- `sequence`: 아미노산은 표준 20종 한 글자 코드, DNA는 `A/C/G/T`를 씁니다. FASTA 파일 자체는 입력할 수 없으므로 서열 부분만 옮기세요.

### `annotations.csv` — 한 행에 한 구간

```csv
sample_id,chain,scheme,segment,start_aa,end_aa,source,expected_sequence
```

- `sample_id`, `chain`은 서열 CSV와 동일해야 합니다. `scheme`은 경계 정의 기준, `source`는 그 출처입니다. 한 사슬에서 기준을 섞지 마세요.
- 사슬마다 `VARIABLE` 1행과 `FR1 → CDR1 → FR2 → CDR2 → FR3 → CDR3 → FR4` 7행이 필요합니다. 일곱 구간은 빈틈과 겹침 없이 `VARIABLE`을 구성해야 합니다.
- `start_aa`, `end_aa`는 **입력 아미노산 서열의 첫 글자부터 1로 세고 양 끝을 포함**합니다. DNA도 번역된 서열 기준입니다. IMGT 번호나 PDB 잔기 번호를 그대로 넣지 마세요. `expected_sequence`는 추출 결과 검증용 선택 열입니다.

### 기존 구조 PDB와 실행 옵션

```bash
python run_pipeline.py my_inputs/sequences.csv my_inputs/annotations.csv structure.pdb my_results --sample-id my_sample --heavy-chain H --light-chain L
```

`H`와 `L`은 예시이므로 실제 PDB 사슬 ID로 바꾸세요. 한 사슬만 매핑하려면 해당 옵션만 사용하세요. `.pdb` 형식만 지원합니다(mmCIF 미지원). Stage 1·2는 입력 CSV 전체를 처리하고, Stage 3는 지정한 샘플의 선택한 사슬만 처리합니다. Stage 3는 첫 구조 모델에서 Cα가 기록된 잔기들을 읽고, 가변 영역 서열이 지정한 사슬에서 정확히 한 번 나타날 때만 매핑합니다.

## 문제 해결

- `File exists`: 기존 결과를 덮어쓰지 않습니다. 결과 폴더 이름을 바꾸세요.
- `unannotated` / `error`: 해당 단계 CSV의 `status`, `error`를 확인하세요. 서열 오류나 주석 누락이 있으면 통합 실행은 그 단계에서 멈추고 이미 만든 CSV는 남깁니다.
- `no exact VARIABLE match`: PDB 사슬 ID, 가변 영역 서열, 구조에 관측되지 않은 잔기가 있는지 확인하세요. 추측해서 매핑하지 않습니다.
- 서열 CSV만 있다면 `python antibody_properties.py sequences.csv properties.csv`로 Stage 1만 실행할 수 있습니다.

계산된 분자량·pI·평균 소수성은 입력 서열과 단순 모델에 기반하며 실측값이 아닙니다. 구조 매핑 결과 역시 실제 항원 접촉이나 결합을 뜻하지 않습니다.
