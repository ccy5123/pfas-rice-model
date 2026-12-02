# 포장 채취용 SOP와 기록지

`docs/rice_sample_processing_KR.md` §3의 체크리스트를 현장에서 그대로 쓸 수 있는 형태로 만든 것입니다.
체크리스트가 "무엇을 왜 기록하는가"라면, 여기는 "어떤 순서로 하고 어디에 적는가"입니다.

| 파일 | 내용 |
|---|---|
| `PFAS_rice_sampling_SOP_KR.docx` | 표준작업지침. A4 세로, 14쪽. 절차별 도식 6장 포함 |
| `PFAS_rice_sampling_record_sheets_KR.docx` | 기록지 R-1 ~ R-8. A4 가로, 9쪽. 인쇄해서 논에 들고 갑니다 |

기록지의 **회색 옅은 글씨는 기입 예시**입니다(현장·품종·날짜는 공란). 그 서식에 맞춰 적으면 됩니다.

## 다루는 범위

SOP는 체크리스트 A–I절을 모두 담습니다: 채취 설계(5장) · 식물 채취와 기관 분리(6장) · 칭량과 건조(7장) ·
뿌리 3분획(8장) · 엽면적(9장) · PFAS 전처리(10장) · 수량(11장) · 증산·사부·조성(12장) · 노출측 물·토양(13장).

각 항목 끝의 `→ 모델` 표시는 그 기록이 닫는 모델 입력과, 지금 그 입력이 무엇으로 돌아가고 있는지를 적은 것입니다.
원문에 근거가 없는 항목(탈착 시약, 탈락 잎몸 수거 방법, 채취 시각 등)은 "팀이 정해 기록"으로 표시했습니다.

## 다시 만들기

```
python validation/sop_figures.py            # 도식 6장 -> docs/figures/sop/ (+ doc/ 200 dpi 사본)
node docs/sop/build_sop_docx.js             # SOP
node docs/sop/build_record_sheets_docx.js   # 기록지
```

도식은 FIGSTYLE v1.2(`validation/figstyle.py`)로 그리고 overlap check를 통과시킨 뒤 저장합니다. 라벨이
한국어라 FIGSTYLE의 폰트 후보(Arial / Liberation Sans / DejaVu Sans)로는 글자가 나오지 않으므로,
`apply_style()` 뒤에 한국어 폰트를 앞에 붙입니다(`apt-get install -y fonts-nanum`). `figstyle.py` 자체는
건드리지 않습니다. Word 문서에는 `docs/figures/sop/doc/`의 200 dpi 사본을 넣습니다(600 dpi 원본은
일부 렌더러가 떨어뜨립니다).

docx는 `docx` npm 패키지로 만듭니다. 문서 기본 문단 간격에 `lineRule: AUTO`를 명시해야 인라인 이미지가
줄 높이에 잘리지 않습니다.
