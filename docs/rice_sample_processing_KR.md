# 벼 시료 처리 방법: 레포가 쓰는 논문들은 벼를 어떻게 채취·분리·세척·건조·칭량·도정했나

> 대상 독자: 논에서 벼를 수확해 기관을 나누고, 씻고, 말리고, 무게를 달고, 도정해서 데이터를 만들 실험 파트.
>
> 원칙
> - 모든 내용은 논문 원문(본문과, 있는 경우 SI)을 직접 읽고 적었다. 쪽 번호를 붙였고, 핵심 문장은 원문을 그대로(영문, 25단어 이하) 인용했다.
> - 원문에 없는 항목은 **"보고 안 함"** 으로 적었다. 일반 지식으로 채우거나 추측하지 않았다.
> - 쪽 번호는 학술지에 인쇄된 쪽이다. Kim 2003은 826–837쪽, Yang 2006은 12–19쪽, Sasaki 2005는 1704–1712쪽이다. Gao 2021, Tang 2026, Li 2025는 논문 번호 체계라 PDF 쪽(1–12)이 곧 논문 쪽이다. ORYZA2000 매뉴얼은 인쇄 쪽이고 PDF 쪽은 인쇄 쪽 + 9다. Tang·Li의 SI는 Word 파일이라 고정된 쪽 번호가 없어서 Text/Table 번호로 인용했다.
> - 항목별 전체 표(논문 × 항목, 247행)는 `docs/literature_db/Growth_Sampling_Protocols.csv`에 있다. CSV의 인용문은 모두 PDF 텍스트와 대조해 확인했다(다단 편집 때문에 텍스트로 대조할 수 없었던 1건은 페이지 이미지로 확인).
> - Yamazaki 2023, Kim 2019, Liu 2023은 처음에 이전 세션의 감사(`docs/sampling_protocols_audit_KR.md`, `docs/literature_db/Sampling_Protocols.csv`)에서 가져왔고, **2026-10-25에 받은 본문 PDF로 다시 확인했다**(§1.9). 같은 날 Kim 2001, Okada 2001, Hasegawa 2017 본문, Bouman & van Laar 2006도 받아 읽었다(§1.10–1.12). Kropff et al. 1994a(ORYZA1 책)는 Wageningen 대학 공개 저장소(https://edepot.wur.nl/297737)에서 전문을 받아 읽었다(§1.5). 그 책이 출처로 드는 Kropff et al. 1993과 Matthews 외 편 1995(3장)는 사용자가 Google Drive로 제공해 읽었다(§1.5). 이 책의 쪽은 인쇄 쪽이다(스캔에 빈 쪽이 빠져 있어 PDF 쪽과의 차이가 일정하지 않다). Yamazaki와 Liu의 SI는 이번에 받지 않았으므로, SI에만 있는 항목은 이전 감사 기록(†)으로 남겨 두었다.
> - 원문 PDF는 저작권 때문에 레포에 넣지 않았다.
> - **갱신(2026-12-02).** 이 문서는 개정 2b 시점의 모델에 맞춰 쓰였다. 논문을 읽은 기록(§1·§2·§4·§5.1·§5.2)은 그대로 두고,
>   **모델 쪽 요구사항이 걸리는 부분만 개정 4 기준으로 고쳤다**: §0의 마지막 단락, §3 체크리스트의 (b) 항과 새 항목
>   26–31(H·I절), 새 §5.3. 고친 자리마다 근거 파일을 적었다. 개정 내용은 `docs/PREREG_sourced_values.md` §7(2a)·§9(2b)·
>   §10(3)·§11(4)과 `CLAUDE.md` §6에 있다. 어떤 논문 인용도 바꾸지 않았다.

---

## 0. 요약

포장(노지) 생장 논문 4편(Kim 2003, Sasaki 2005, Yang 2006, Gao 2021)은 큰 틀이 같다. 생육단계(분얼기, 유수형성기, 출수·개화기, 등숙 중기, 성숙기)에 맞춰 날짜를 잡았고, 보호구(border) 포기는 빼고 몇 포기를 통째로 파냈다. 기관은 잎몸 / 줄기(잎집 포함) / 이삭으로 나눴고(Kim·Sasaki·Gao는 뿌리도), 80 °C 오븐(Kim, Yang, Gao)이나 동결건조(Sasaki)로 말린 뒤 **건물중만** 보고했다. 차이가 나는 지점은 이렇다.

- 건조: 80 °C에서 1주(Kim 2001·2003)인지, 항량까지(Yang, Gao)인지, 동결건조(Sasaki, Tang, Li)인지. Yamazaki는 이전 감사 기준으로 식물체 전체를 70 °C에서 1주 말린 **뒤에** 기관을 나눴다.
- 고사엽: 녹색 잎과 고사엽을 따로 칭량했는지. 따로 단 논문은 Kim 2001·2003, Yang, Gao, Bouman & van Laar 2006(IR72DS92를 포함한 IRRI 시험)이고, 나누지 않은 논문은 Sasaki, Tang, Li다.
- 뿌리: 정해진 흙 부피를 팠는지. Kim은 포기마다 폭 30 × 길이 17.5 cm 블록을 팠는데, 깊이를 같은 실험에 대해 Kim 2001은 **20 cm**(1998–1999), Kim 2003은 **15 cm**(1998–2000)로 적었다. 나머지는 채취 부피를 보고하지 않았고, Yang은 뿌리를 아예 다루지 않았다.
- "낟알"의 실체: 임실 영화의 건물중(Kim), 14% 수분 수량(Yang), "dry grain yield"(Gao), 정의 없는 chaff/endosperm(Tang), 정의 없는 grains/paddy rice(Li). Yamazaki는 왕겨/쌀겨/백미, Kim 2019는 현미다.
- PFAS 시료 세척수: 탈이온수(Tang), 증류수(Li), 수돗물 후 Milli-Q(Yamazaki).

**어느 논문도 보고하지 않은 항목**도 있다.
- 기관별 생중량과 수분 함량. Tang은 조직을 분리 직후 생중량으로 달았지만 값은 내지 않았다.
- 채취 시각, 저울 정밀도, 뿌리 세척에 쓴 체 눈금.
- 철·망간 피막(plaque) 제거.
- **떨어진(탈락) 잎몸을 수거했는지 여부.**
- 제현·도정 조건(생장 논문 전부, Tang, Li). 천립중은 Kim 2001 Table 2가 유일하다(낟알 1개 23.6–25.9 mg, 대기 CO₂). Bouman & van Laar 2006은 쟀다고만 쓰고 값은 싣지 않았다.

이 공백 가운데 **모델에 가장 직접 걸리는 것**은 다음과 같다(개정 4 기준. 순위는 출처 있는 범위를 양 끝으로 옮겼을 때
각 입력이 만드는 밴드 폭으로 정했다 — `params/input_range_band.json`의 `attribution`, 11물질 × 3기관).

| 기관 | 밴드 폭(중앙값) | 1위 입력 | 해당 물질 |
|---|---|---|---|
| 뿌리 | ÷1.13 / ×1.82 | 성숙기 뿌리 수분 θ(DVS 2) | PFBA–PFHpA (4) |
| | | 세포벽 흡착 K_cw | PFOA |
| | | 뿌리 세포벽 비율 f_cw | PFBS |
| 짚 | ÷1.55 / ×2.55 | **작물 모수 세트(일본 품종)** | PFBA–PFOA, PFBS (6) |
| 현미 | ÷2.30 / ×7.63 | **작물 모수 세트** | PFBA–PFOA (5) |
| 세 기관 모두 | | 노출 경로(시즌 중 공극수 농도) | PFNA–PFDoDA, PFOS (5) |

- **작물 모수 세트**가 짚과 현미 밴드의 1위다. 품종 보정된 ORYZA 세트가 Koshihikari·Kasalath에는 없어서 다른 자포니카 세트
  여러 개(Gao 2021, Wu 2022, Artacho 2011, Lu 2020)를 범위의 끝으로 쓰고 있다. 아래 §3 A·B·E가 바로 이 자료를 만드는 설계다.
- **θ_fw는 더 이상 고정 미출처값이 아니다.** 개정 2a부터 출처 있는 단계별 앵커 2점(DVS 0.65, DVS 2.0)을 DVS에 선형
  보간한다(`params/rice_theta_stage_sourced.csv`, PREREG 7.1). 그래도 **계절 경로를 실측한 벼 자료는 없고**, 앵커 사이가
  선형이라는 것은 가정이며, 줄기는 줄기만 잰 자료가 없어 지상부 전체 값이 대신 들어가 있다.
- **노출측**(관개수·공극수 시계열, 침투량, 깊이별 토양)은 장쇄와 PFOS에서 세 기관 모두의 1위다. 단쇄 5물질(PFBA, PFHxA,
  PFHpA, PFOA, PFBS)은 현장 토양이 허용하는 어떤 Kd로도 수확 후 토양 농도가 맞지 않아 아직 열려 있다(개정 3, PREREG 10.6).
  식물만 채취해서는 닫히지 않는다(§3 I).
- 이삭축(rachis)은 출처가 **전혀 없어** 물리적 범위를 그대로 돌린다(§5.3).

---

## 1. 논문별 처리 방법

### 1.1 Kim et al. 2003, *Global Change Biology* 9:826–837 (Shizukuishi FACE, Akitakomachi)

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 장소·연도 | 일본 이와테현 Shizukuishi(모리오카 인근) Rice FACE, 1998–2000. FACE 논 4개, 대조(ambient) 논 4개. 대조구는 FACE 링에서 90 m 이상 떨어져 있다 | 826, 827 | "a free air CO2 enrichment (FACE) experiment was conducted at Shizukuishi, Iwate, Japan" |
| 품종 | Akitakomachi | 828 | "seed of rice cv. Akitakomachi was obtained from crops grown locally" |
| 재배 형태 | 노지 담수 논. N 처리구(LN/HN)는 30 cm PVC 판을 흙에 10 cm 박아 분리했다 | 829 | "by a 30 cm PVC board barrier pushed 10 cm into the soil" |
| 재식 | 포기 간격 17.5 cm, 줄 간격 30 cm(19.05 hills m⁻²), 포기당 3본, 손 이앙 | 828–829 | "Hills and rows were 17.5 and 30 cm apart, respectively (equivalent to 19.05 hills m−2)" |
| 육묘·이앙 | 흐르는 물에 침종하고 발아 직후 트레이에 파종했다. 1998·1999년은 비료 함유 암면 매트에 시판 육묘 상토를 덮었고, 2000년은 육묘 상토만 썼다. 트레이는 비닐 챔버에 두었다. 출아 후 14일(1998), 23일(1999), 24일(2000)에 이앙했다(5월 21일/20일/22일) | 828–829 | "hand-transplanted in groups of three (referred to as a hill)" |
| 물관리 | 전 기간 담수. 7월 중순에 5일 중간낙수, 수확 약 10일 전부터 낙수 | 829 | "flooded throughout the season except for a five day summer drainage in mid-July" |
| 채취 시기 | 5회: 분얼 중기, 유수형성기(PI), 개화기, 등숙 중기, 성숙기에 맞췄다. 이앙 후 일수는 Table 1에 있다(MN 1999년: 32/62/88/105/123 DAT) | 829, Table 1 828 | "Sample dates were chosen so as to coincide as close as possible to the mid-tillering, PI, anthesis, mid-ripening and grain maturity growth stages" |
| 생육단계 사건 날짜 | **보고 안 함**. 출수·개화·성숙의 실제 날짜가 없고, 채취일만 단계 이름으로 붙어 있다 | – | – |
| 회당 포기 수·반복 | MN: 1998년은 구당 3곳 × 4포기, 1999·2000년은 구당 2곳 × 6포기. HN: 구당 1곳 × 4포기(1998) 또는 6포기. LN: 1999·2000년 구당 1곳 × 4포기. 블록 4개(블록마다 FACE 1구 + 대조 1구) | 829 | "four hills were sampled from three locations in each plot in 1998 and six hills from two locations in each plot" |
| 포기 선정 | 이웃 포기의 교란을 최소화하도록 골랐다. 처음 두 번의 채취 자리는 보호구에서 가져온 예비 포기로 다시 심었고, 그 포기는 이후 채취하지 않았다. 평균 분얼수 포기를 고르는 식의 대표성 기준은 **보고 안 함** | 829 | "Hills were sampled so as to minimize disturbance of the neighbouring hills." |
| 채취 시각 | **보고 안 함** | – | – |
| 뿌리 채취 | 포기마다 흙 블록(폭 30 cm × 길이 17.5 cm × 깊이 15 cm)을 파냈다. 이 블록 크기는 같은 논문의 줄·포기 간격과 같은 숫자다 | 829 | "a block of soil 30 cm wide, 17.5 cm long and 15 cm deep around each individual hill was dug up" |
| 뿌리 세척 | 1998년은 포기의 1/2, 1999년은 1/3, 2000년은 1/6만 흐르는 물로 씻었다. 나머지 포기의 뿌리량은 씻은 포기의 지상부:뿌리 **건물중** 비로 추정했다. 체 눈금과 피막 처리는 **보고 안 함** | 829 | "soil and other extraneous matter was carefully cleaned from the root system under running water" |
| 기관 분리 | 녹색 잎몸, 고사 잎몸, 줄기(잎집 포함), 이삭(있을 때), 뿌리 | 829 | "The plants were separated into living and senesced leaf laminae, stem (including leaf sheath), panicles (when present) and roots" |
| 고사엽 | 따로 칭량했다(Table 2의 SLdw). **떨어진 잎몸을 모았는지 잃었는지는 보고 안 함** | 831 | "senescent leaf dry weight on a ground area basis" |
| 엽면적 | 포기의 절반에서 녹색 잎면적을 쟀다. 측정 기기·방법은 **보고 안 함** | 829 | "green leaf area was measured for half the hills" |
| 건조·칭량 | 강제송풍 오븐에서 **80 °C, 1주**. 기관별로 따로 말리고 달았다. 생중량과 저울 정밀도는 **보고 안 함** | 829 | "The dry weight of the plant parts was determined separately after drying at 80 °C in a forced air oven for 1 week." |
| 분쇄 | 질소 분석용으로 0.5 mm 체 눈금 분쇄(원문 "milling"은 여기서 분쇄 뜻이고 도정이 아니다). micro-Kjeldahl로 분석 | 829 | "After milling (0.5 mm mesh), the N content of all plant parts was determined separately" |
| 수량 | 성숙기에 LN 18포기(1998·1999)/40포기(2000), MN 54포기(1998)/60포기(1999·2000), HN 10/20/40포기를 수확했다. 임실 영화 수를 세고 낟알 질량을 쟀다. **수량 = 임실 영화의 건물중**(14% 환산 아님). 탈곡, 임실/불임 분리 방법, 제현·도정, 천립중은 **보고 안 함** | 829 | "Grain yield was defined as the dry weight of fertile spikelets." |
| 기관 수분 | **보고 안 함** | – | – |

### 1.2 Sasaki et al. 2005, *Plant Cell Physiol.* 46:1704–1712 (Shizukuishi FACE 1999)

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 장소·연도 | FACE 시설(상세 설명은 Okada et al. 2001 인용). 본문에 지명이 직접 나오지는 않고, 잎 질소를 "같은 장소"(Kim et al. 2003)에서 쟀다고 쓴다. 1999년 | 1710, 1709 | "measured at the same site (Kim et al. 2003)" |
| 품종·재배 | Akitakomachi, 담수 논 | 1710 | "All plants were grown in flooded conditions." |
| 육묘·재식 | 흐르는 물에서 발아시키고, 유근이 나오자마자 비료 함유 암면 매트 트레이에 파종했다. 트레이는 비닐 챔버에 두었다. 출아 후 23일째인 5월 20일에 포기당 3본으로 이앙. 17.5 × 30 cm(19.05 hills m⁻²) | 1710 | "At 23 days after emergence, on 20 May, seedlings were transplanted into the paddy field at three per hill." |
| 생육단계 사건 날짜 | 유수형성기는 이앙 후 약 54일(7월 13일). 출수는 78 DAT(8월 6일, 대조구), 75 DAT(8월 3일, FACE). 성숙일은 **보고 안 함** | 1710 | "The plants reached the panicle initiation stage around 54 days after transplanting (DAT) (13 July), and heading days were 78 DAT" |
| 채취 시기 | 생장 분석은 33, 65, 94, 119 DAT(분얼 중기, 출수 전, 등숙기, 성숙기). LAI는 32, 62, 88, 105, 123 DAT | 1710 | "Plants were sampled for growth analysis at 33 (22 June), 65 (24 July), 94 (22 August), and 119 DAT (16 September)." |
| 회당 포기 수 | 생장 분석은 회당 4포기이고, ¹³C 측정에 쓴 포기와 같다. LAI는 회당 16포기 | 1710 | "Four hills were sampled at each sampling and these were the same plants that we used for measurement of 13C." |
| 포기 선정 | 생장 분석 포기는 ¹³C를 공급한 포기다(투명 PVC 봉지를 120–180분 씌움). 대표성 기준은 **보고 안 함** | 1710 | "Each treated hill was covered with a transparent bag made of 0.10-mm-thick polyvinylchloride film" |
| 채취 시각 | **보고 안 함**. 저녁이라고 적은 것은 군락 호흡 측정뿐이다 | – | – |
| 뿌리 | 흐르는 물로 흙과 이물질을 씻은 뒤 동결건조했다. 채취한 흙 부피·깊이, 체 눈금, 피막 처리는 **보고 안 함** | 1710 | "Roots were carefully cleaned under running water to remove soil and other extraneous matter, and then freeze-dried." |
| 기관 분리 | 잎몸, 줄기(잎집 포함), 뿌리, 이삭. 그림 4 설명에서 줄기는 잎집과 稈(culm)을 합친 것이다. 녹색/고사 잎 구분과 떨어진 잎몸 처리는 **보고 안 함** | 1710, 1706 | "Stem includes leaf sheath and culm." |
| 건조·칭량 | 잎몸·줄기·이삭은 바로 −80 °C에 보관한 뒤 동결건조했다. 건조 후 기관별 건물중을 쟀다. 생중량과 저울 정밀도는 **보고 안 함** | 1710 | "Leaf blades, stems, and ears were immediately stored at –80°C, and then freeze-dried." |
| 엽면적 | 녹색 잎면적. 기기·방법은 **보고 안 함** | 1710 | "Sixteen hills were sampled at each sampling." |
| 낟알·수량 | **보고 안 함**. 수량은 Kim et al. 2001을 인용했다 | – | – |

### 1.3 Yang et al. 2006, *Field Crops Res.* 98:12–19 (Wuxi FACE, Wuxiangjing 14)

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 장소·연도 | 중국 장쑤성 Wuxi, Nianyu Farm(31°35′N, 120°30′E, 해발 5 m), stagnic anthrosol, 벼–밀 윤작. 2001–2003 | 12–13 | "where the soil is classified as stagnic anthrosols (local name, huangni soil)" |
| 품종 | 논문 표기는 "Wuxiangging 14"이고 Hasegawa 2017 SI는 "Wuxiangjing 14"로 쓴다. 조생 만생종 자포니카, 이삭당 영화 평균 155개 | 13 | "Early-maturing late japonica cv. Wuxiangging 14" |
| 재배 형태 | 노지 논. FACE 링 3개(팔각형, 지름 12 m), 대조 링 5개 | 13 | "three FACE rings in octagon, 12 m in diameter (hereinafter called FACE plots), and five similar ambient rings" |
| 재식 | 포기당 3본, 손 이앙. 원문은 17.5 × 30 cm 간격이 24 hills m⁻²에 해당한다고 쓰지만, 17.5 × 30 cm는 계산하면 **19.05 hills m⁻²**다(논문 안의 불일치. Hasegawa 2017 SI도 24로 적었다) | 13 | "Spacing of the hills was 17.5 by 30 cm, (equivalent to 24 hills m−2)." |
| 육묘·이앙 | 5월 18일 파종, 대기 조건에서 육묘, 6월 13일 손 이앙. 육묘 방식은 **보고 안 함** | 13 | "Rice seeds were sown on 18 May. The seedlings grown under ambient air were manually transplanted" |
| 물관리 | 6/13–7/10은 약 5 cm 담수, 7/11–8/4은 여러 번 완전 낙수, 8/5부터 수확 10일 전까지는 간단관개 | 14 | "about 5 cm in depth from 13 June to 10 July, and drained dry several times from 11 July to 4 August" |
| 채취 시기 | 분얼 중기, PI, 출수기(50% 출수), 등숙 중기, 성숙기. 2001년: 28·51 DAT, 출수기, 출수 후 20일, 성숙기. 2002년: 27·47 DAT, 출수기, 출수 후 20일, 성숙기. 2003년: 28·45 DAT, 출수기, 출수 후 30일, 성숙기 | 14 | "coincide as much as possible with the mid-tillering, PI, heading (50% of plant headed), mid-ripening and grain maturity stages" |
| 생육단계 사건 날짜 | **보고 안 함**(출수·성숙 날짜 없음) | – | – |
| 포기 선정·수 | 소구 여러 곳에서 100포기의 줄기 수를 세고, **평균 줄기 수를 가진 5포기**를 골랐다. 채취 뒤 빈자리는 보호구 포기로 다시 심고 이후 채취하지 않았다 | 14 | "the number of stems in 100 hills was counted at different places in each subplot" / "five plants with the mean stem number were selected" |
| 채취 시각 | **보고 안 함** | – | – |
| 뿌리 | **보고 안 함**. 뿌리 채취에 대한 기술이 없고, 표는 지상부만 있다 | – | – |
| 기관 분리 | 녹색 잎, 고사엽, 줄기(잎집 포함), 이삭. 그런데 Table 3은 잎/줄기/이삭(spike) 비율 세 가지만 제시하고, "Leaf"에 고사엽이 들어 있는지는 **보고 안 함**. 떨어진 잎몸 처리도 **보고 안 함** | 14, 16 | "The samples were separated into living and dead leaf tissue, stem (including leaf sheath), and panicle (when applicable)." |
| 엽면적 | 5포기 중 2포기에서 녹색 잎면적을 쟀다. 기기·방법은 **보고 안 함** | 14 | "For two of the five hills green leaf areas were measured." |
| 건조·칭량 | 오븐 **80 °C, 항량까지** 말린 뒤 칭량. 생중량과 저울 정밀도는 **보고 안 함** | 14 | "All the plant parts were oven-dried at 80 °C to constant weight and weighed." |
| 수량 | 소구당 2 m²(보호구 제외)의 식물 전체를 수확했고, **수분 0.14 g H₂O g⁻¹ 생중량(14%)** 으로 환산했다. 탈곡, 임실/불임 분리, 제현·도정, 천립중은 **보고 안 함**(고찰에 임실률·낟알 무게가 나오지만 측정법은 없다) | 14 | "after the grains were adjusted to a moisture content of 0.14 g H2O g−1 fresh weight." |
| 수확지수 정의 | 이 논문의 HI는 성숙기 지상부 건물중 가운데 **이삭(spike) 비율**이다. 이삭축과 왕겨가 포함되므로 낟알 기준 HI가 아니다 | 18 | "the spike DM proportion at grain maturity, which is also called HI" |

### 1.4 Gao et al. 2021, *Agric. Water Manage.* 250:106864 (헤이룽장 Qing'an, 한랭지 자포니카)

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 장소·연도 | Qing'an Irrigation Experimental Station(46°58′06″N, 127°39′37″E), 중국 동북부 쑹넌 평원. 2018, 2019 | 2 | "Field experiments were conducted at Qing'an Irrigation Experimental Station" |
| 품종·재배 | Suijing-18. 라이시미터나 소구가 아닌 정비된 농지에서 관행 담수(basin) 관개 | 3 | "Traditional flood irrigation (i.e. basin irrigation) was applied in our experiment." |
| 재식 | 20 hills m⁻², 포기당 5본. 포기·줄 간격은 **보고 안 함** | 3 | "The planting density was 20 hills per m2 and 5 plants per hill." |
| 육묘·이앙·수확 | 두 해 모두 4월 15일 파종, 5월 16일 이앙. 수확은 9월 18일(2018), 9월 21일(2019). 육묘 방식은 **보고 안 함** | 3 | "The crop was sown on April 15th and transplanted on May 16th in both 2018 and 2019" |
| 생육단계 | Table 2에 연도별 단계 기간이 날짜로 있다(예: 2018년 blooming 7/23–8/3, yellow ripe 8/19–9/18). Table A1의 모델 입력값은 출아 DOY 111, 이앙 136, PI 191, 개화 214, 성숙 261이고 연도는 적혀 있지 않다 | Table 2 p.4, Table A1 p.11 | – |
| 채취 시기·반복 | 시험포 안 3지점에서 약 10일 간격으로 채취했고, 중요한 생육기에는 더 자주 했다. 2018년 9회, 2019년 10회. 반복은 2018년 시험포 3곳 × 3반복, 2019년 시험포 1곳 × 3반복 | 3 | "Crop sampling and observation were taken at three sites within the experimental field about every 10 days during the crop seasons" |
| 회당 포기 수, 포기 선정, 채취 시각 | **보고 안 함** | – | – |
| 기관 분리 | 뿌리, 줄기, 녹색 잎, 고사엽, 이삭. 잎집을 어디에 넣었는지는 **보고 안 함** | 3 | "separated into different components: roots, stems, green leaves, dead leaves and storage organ (i.e. panicles)" |
| 뿌리 | 분리했다고만 쓴다. 채취 부피, 깊이, 세척, 피막 처리는 **보고 안 함**. 뿌리 측정값은 논문에 실리지 않았다(그림 3은 D-AGB, DWST, DWGL, DWSO, LAI만) | 3, Fig. 3 p.8 | – |
| 고사엽 | 고사엽 건물중(DWDL)을 쟀지만 그림에는 없다. D-AGB는 "dry aboveground green biomass"로 정의된다. 떨어진 잎몸 처리는 **보고 안 함** | 3, 8 | "including the dry aboveground green biomass (D-AGB) and the dry biomass of stems, green leaves, dead leaves, and panicles" |
| 엽면적 | 잎마다 길이와 너비를 재서 LAI = 0.75 · ρ · (1/3) · ΣΣ l·b로 계산했다(식 1, Han et al. 2009). 0.75는 형상계수, ρ는 재식밀도 | 3 | "the leaf length and width were measured for each leaf, and the LAI was calculated using Eq. (1)" |
| 건조·칭량 | 오븐 **80 °C, 항량까지**. 생중량과 저울 정밀도는 **보고 안 함** | 3 | "The dry biomass was measured by oven drying at 80 ℃ to the constant mass" |
| 수량 | 수확 때 1 m² × 6반복. "Dry grain yield"라고만 써서 오븐 건조 기준인지 14% 환산인지는 **보고 안 함**. 탈곡, 제현·도정, 천립중도 **보고 안 함** | 3 | "Dry grain yield was collected at 1 m2 with six replicates during harvest." |

### 1.5 Bouman et al. 2001, ORYZA2000 매뉴얼: IR72DS92 시험(IRRI, 1992 건기)

매뉴얼에는 IR72DS92 시험의 **실험 자료 파일**(§7.2)만 실려 있다. 시료를 어떻게 처리했는지는 없다.

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 장소·연도·품종 | IRRI 시험포(14.22N, 121.25E, 23 m), 1992 건기, IR72. 질소 3수준 시험이고(§8.1.1), §7.2의 예시 파일은 225 kg N 처리다(이앙·분얼 중기·PI에 각 60, 개화기 45) | 153, 191–192 | "Experimental site: IRRI farm, 14.22N, 121.25E, 23m" |
| 재식(모델 입력값) | 포기당 5본, 25 hills m⁻², 묘판 1000본 m⁻² | 157 | "NH = 25. ! Number of hills (no m-2)" |
| 육묘·이앙 | 1992년 1월 4일 파종, 1월 16일 이앙(묘판 12일) | 157 | "Transplanting date January 16, 1992; sowing date Jan. 4." |
| 생육단계(관측) | 이앙 DOY 16, PI DOY 58, 개화 DOY 83, 성숙 DOY 114 | 161 | "IDOYPI = 58 ! Day of panicle initiation" |
| 관측 항목 | 녹색 잎(WLVG), 고사엽(WLVD), 줄기(WST), 이삭(WSO, panicle dry weight), 지상부 합계(WAGT), LAI, 잎 질소. 단위는 kg 건물 ha⁻¹이고 관측일은 DOY 4, 16, 34, 58, 68, 83, 97, 114. **뿌리 관측값은 없다** | 161–164 | "Observed values can be given for green leaf weight (WLVG; kg dry matter ha−1)" |
| 잎집 | 매뉴얼은 줄기와 잎집을 함께 다룬다("stem (or sheath)"). IR72DS92 채취에서 잎집을 어디에 넣었는지는 **보고 안 함** | 37 | "stem (or sheath) area index (SAI)" |
| 시료 처리 | 매뉴얼에는 회당 포기 수, 반복, 건조 온도, 뿌리, 탈곡이 모두 **없다**. 매뉴얼은 시험 정보를 Kropff et al. (1994a)로 미룬다. 그 책(아래 네 줄)과 Bouman & van Laar 2006(§1.11)이 반복·포기 수·육묘를 채운다. **건조 온도, 뿌리, 탈곡은 두 문헌 어디에도 없다** | 191–192 | "More information on this experiment and on the application of ORYZA2000 is given by" |
| 시험의 정체(Kropff 1994a) | ORYZA1 매개변수는 IRRI 1992 건기 IR72 225 kg N 처리에서 왔다. 매뉴얼의 IR72DS92 파일과 같은 처리다 | Kropff 43 | "Oryza sativa cv. IR72, IRRI, Dry Season (M10) at 225 kg N" |
| 설계·육묘(Kropff 1994a) | 4반복 분할구(N 처리가 주구, 품종이 세구). 트레이에서 기른 12일묘 | Kropff 57 | "Treatments were laid out in four replicates in a split plot design" / "Twelve-days-old seedlings grown in trays were used." |
| 채취(Kropff 1994a) | 주요 생육단계와 그 사이에 **회당 12–14포기**를 채취해 LAI와 기관 건물중을 쟀다. Bouman & van Laar 2006은 14포기라고 쓴다(§1.11). 어느 기관을 쟀는지는 나열하지 않는다 | Kropff 57 | "At the major phenological stages and in between, 12-14 hills were sampled and analysed for LAI and dry weights of the organs." |
| 채취(Kropff et al. 1995, Matthews 외 편 책 3장) | 1992 건기 1월 16일 이앙, 분할구 4반복. 정기적으로 **구당 12포기**를 채취해 LAI, 건물중, 질소를 **잎몸·줄기·이삭**에서 쟀다. 측정 기관에 뿌리는 없다. 포기 수는 12(이 책), 12–14(Kropff 1994a), 14(Bouman & van Laar 2006)로 문헌마다 다르다 | Matthews 1995, 47·49 | "12-hill samples nwe taken from each plot to monitor LAI, dry matter, and N content in the leaf blades, stems, and panicles"(원문 오식 nwe = were) |
| 출처 사슬의 끝(Kropff et al. 1993) | 매뉴얼 → Kropff 1994a → Kropff et al. 1993으로 이어지는 마지막 문헌도 "기관 건물중과 조직 질소를 주기적으로 쟀다"고만 쓴다. **건조 온도와 뿌리 처리는 이 시험의 어느 문헌에도 없다** | *J. Agr. Met.* 48:796 | "Dry weights of organs and N concentration of tissue were measured periodically." |
| 분배계수(Kropff 1994a) | 연속한 두 채취 사이 새 건물이 기관별로 얼마씩 갔는지로 구한다. 그림(Fig. 3.4)은 잎·줄기·이삭만 다루고, 뿌리 분배표(FRTTB)는 값만 있고 출처를 쓰지 않는다 | Kropff 49 | "These fractions are derived by analysing the fractions of new dry matter production allocated to the plant organs between two subsequent harvests." |
| 자료 요건(매뉴얼 지침) | 분배계수를 구하려면 무게 관측을 모두 같은 날 해야 하고, LAI도 가능하면 같은 날 잰다. 고사엽을 재지 않으면 개화 후 감소를 반영할 수 없다. 정조 수량은 14% 수분 기준(WRR14 = WRR/0.86)이다 | 164, 172, 74 | "all the weight observations should be made on the same dates and preferably also for the leaf area index" / "this maximum value is used for partitioning calculations when dead leaves are not measured" |

### 1.6 Hasegawa et al. 2017 SI, Table S1 (두 FACE 시험의 조건 요약)

| 항목 | 내용 | 쪽 |
|---|---|---|
| 일본(Shizukuishi) | 39°38′N/140°57′E. Andosol(모래 43.1%, 실트 31.4%, 점토 25.5%, 용적밀도 0.73 g cm⁻³, 경작층 12.3 cm, 전탄소 82.5 g kg⁻¹). Akitakomachi, 평균 생육기간 146일, 이삭당 영화 81개. 파종은 5/1(1998), 4/23(1999), 4/23(2000), 이앙은 5/21, 5/20, 5/22. **19 hills m⁻²** | SI p.3 |
| 중국(Wuxi) | 31°37′N/120°28′E. Stagnic anthrosol(용적밀도 1.2, 경작층 13.0 cm). Wuxiangjing 14, 158일, 이삭당 영화 155개. 파종 5/18, 이앙 6/13. **24 hills m⁻²** | SI p.3 |
| 시료 처리 | **보고 안 함**(조건 요약표일 뿐이다) | – |

이 표의 파종일로 계산한 Shizukuishi 묘판 기간은 20/27/29일이다. Kim 2003의 이앙 시점("출아 후 14/23/24일")과 모순되지 않는다. 기산점이 파종이냐 출아냐의 차이다.

### 1.7 Tang et al. 2026, *J. Hazard. Mater.* 502:141017 (포트, Nipponbare, PFOA/PFOS/GenX)

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 장소·연도 | 스크린하우스 포트 시험. 토양은 저장대학 농업시험장(항저우) 표토 0–20 cm를 5점 채취법으로 모았다. 스크린하우스 위치와 시험 연도는 **보고 안 함** | 2, 3 | "All experiments were systematically maintained within a screenhouse facility" |
| 포트·토양 | HDPE 버킷(윗지름 18 cm, 높이 16 cm)에 흙 2.5 kg, 묘 20본. 처리마다 3반복, 무작위 배치. 흙은 2 mm 체로 거르고 풍건한 뒤 메탄올 1 L로 PFAS를 넣고 2주 안정화했다. 수분은 건중 기준 40% | 2–3 | "Each treatment consisted of 20 rice seedlings, 2.5 kg of soil, and an individual high-density polyethylene bucket" |
| 육묘 | 종자를 10% H₂O₂로 10분 소독하고 탈이온수로 5번 헹궜다. 30 °C 암조건에서 72시간 발아 → 육묘 트레이 수경 5일 → 1/2 Kimura B 양액(pH 5.6, 72시간마다 교체, 26 °C, RH 80%, 2000 lux) → 4주 묘를 시험에 사용 | 3 | "Four-week-old seedlings exhibiting morphological uniformity were selected for experimental treatments" |
| 물·시비 | 분얼 후기와 등숙기를 빼고 2–3 cm 담수. 관개수는 탈이온수, 무시비 | 3 | "this experiment strictly excluded supplemental fertilization and utilized deionized water for irrigation" |
| 채취 시기 | 노출 150일 뒤 수확, 매월 채취(1–5개월). 날짜와 생육단계는 **보고 안 함** | 3 | "Rice was harvested after 150 days of exposure, with samples collected monthly throughout its entire life cycle." |
| 회당 식물 수 | 버킷당 20본, 처리당 3버킷이라는 것만 있다. **매월 몇 본을 뽑았는지는 보고 안 함** | 3 | "Each treatment including PFAS-free controls was conducted in triplicate." |
| 채취 시각 | **보고 안 함**. 묘 단계의 생리 조작을 "표준화된 채취 시간대"에 맞췄다고만 쓰고, 그 시간대가 언제인지는 없다 | 3 | "synchronized to circadian rhythms through standardized sampling windows" |
| 세척 | 붙은 흙 입자를 탈이온수로 조심스럽게 헹궜다. 성숙기 생장 측정 때도 탈이온수로 흙을 씻었다. **헹굼 횟수, 피막 제거는 보고 안 함**. 종자 소독 뒤의 "5번 헹굼"은 조직 세척이 아니다 | 3 | "Each sample was carefully rinsed with deionized water to remove attached soil particles" |
| 기관 분리 | 뿌리, 줄기(2.6절에서는 stalk), 잎, 왕겨(rice chaff), 배젖(endosperm). 잎집 배정, 고사엽 구분, **chaff와 endosperm의 정의, 탈곡·제현·도정 여부는 보고 안 함** | 3 | "divided into five parts: roots, stems, leaves, rice chaff, and endosperm" |
| 생중량 | 분리 직후 조직 무게를 달았다(생중량). 성숙기에는 식물체와 이삭의 생물량을 따로 쟀다(그림 1, FW). 기관별 생중량 **값은 논문에 없다** | 3, Fig. 1 p.4 | "The plant tissues were immediately weighed" |
| 건조·분쇄 | PE 봉지에 밀봉 → 동결건조기에서 −80 °C 동결건조 → 분말. 분쇄 기기는 **보고 안 함** | 3 | "sealed in polyethylene bags, freeze-dried at − 80 °C in a freeze-dryer, and ground into powders" |
| 분석량 | 동결건조 분말 1 g을 메탄올 5 mL로 초음파 추출했다. SI Text S2에 따르면 추출은 3번 반복 | 3, SI Text S2 | "1 g of freeze-dried powder of rice (root, stalk, leaf, rice chaff, endosperm) and soil samples were extracted by ultrasonication in 5 mL of methanol" |
| 오염 관리 | 전 과정에 폴리프로필렌 재질을 썼고, 모든 용기를 Milli-Q 물로 미리 씻었다 | SI Text S2 | "polypropylene materials were used throughout the experimental process and all containers were pre-washed with Milli-Q water" |
| 보관 | 조직은 PE 봉지에 밀봉해 동결건조했고, 토양은 분석 전 −20 °C에 보관했다. 분말 보관 조건은 **보고 안 함** | 2, 3 | "All samples were stored at –20 ◦ C refrigerator before the analyses." |
| 농도 기준 | 건중 기준 | 7 | "The Bioconcentrations (based on dry weight)" |
| 수량·수분 기준 | **보고 안 함**. SI Text S3의 "백미(GB/T 1354-2018) 수분 15.5% 이하"는 섭취 안전 기준을 계산하는 데 쓴 값이고, 분석 시료에 대한 설명이 아니다 | SI Text S3 | "that the moisture content of japonica rice shall not exceed 15.5%" |
| chaff 관련 언급 | 결론부에서 왕겨·배젖 농축을 "rice bran feed" 같은 부산물을 통한 2차 오염과 엮어 말한다. **정의는 아니다** | 9 | "suggesting vigilance against secondary pollution from agricultural and sideline products (such as rice bran feed)" |

### 1.8 Li et al. 2025, *J. Hazard. Mater.* 492:138256 (톈진 논, Jinyu Japonica No.22)

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 장소·연도·품종 | 톈진 교외 논(38°34′N, 116°43′E), 1년 1작, 100 m × 100 m가 넘는 필지. 2023년 7–10월. Jinyu Japonica NO.22 | 2 | "Expansive paddy fields that cultivate one crop of rice annually, which exceed 100 m × 100 m, were chosen for this study." |
| 재식·이앙·물관리·시비 | **보고 안 함** | – | – |
| 채취 시기 | 분얼기, 출수기, 등숙기(filling), 유숙기(milk-ripening), 완숙기(ripening). **날짜는 보고 안 함** | 2 | "tillering, heading, filling, milk-ripening, and ripening" |
| 반복 | 3반복. 반복마다 20 m × 20 m 구역에서 부분시료 5개를 모았다. 부분시료당 포기 수와 포기 선정 기준은 **보고 안 함** | 2 | "with each replicate comprising five sub-samples sourced from an area spanning 20 m × 20 m" |
| 운반 | PP 봉지에 밀봉하고 아이스백에 넣어 바로 실험실로 옮겼다 | 2 | "All the samples were sealed in polypropylene (PP) bags, stored in ice bags, and transported to the laboratory immediately." |
| 세척 | 채취 당일 증류수로 흙 입자를 씻었다. **헹굼 횟수, 뿌리 채취 부피, 피막 제거는 보고 안 함** | 2 | "On the same day, these plant samples were carefully washed with distilled water to remove soil particles." |
| 기관 분리 | 방법 절은 "뿌리, 잎(줄기 포함), 낟알"이라고 쓰는데, Table 1과 SI Table S6은 뿌리/줄기/잎/낟알을 **따로** 보고한다(논문 안의 불일치). 낟알은 출수기부터 있다. 잎집, 고사엽, **낟알이 왕겨를 포함하는지와 제현·도정 여부는 보고 안 함** | 2, Table 1 p.4 | "Plant samples were divided into roots, leaves (including stems), and grains." |
| 건조·분쇄 | 동결건조(온도·시간 **보고 안 함**) 후 전동 분쇄기로 분말. 조직 1 g을 아세토니트릴 6 mL로 초음파 추출, 3번 반복(SI) | 2, SI | "Both soil and plant samples were freeze-dried and ground into powder using an electric grinder" |
| 낟알 단백질 | 자동 켈달 질소분석기(KDY-9830)로 쟀다. 7.84–14.55% | 6 | "determined by an automatic Kjeldahl nitrogen meter (KDY-9830" |
| 생물량·생중량·수분 | **보고 안 함** | – | – |
| 농도 기준 | 건중(ng/g dw) | 3 | "the root, stem, leaf, and grain (ng/g dw)" |

### 1.9 PFAS 데이터셋 3편 (본문 재확인; †는 SI에만 있어 이번에 재확인하지 못한 항목)

처음 출처는 `docs/literature_db/Sampling_Protocols.csv`다. 2026-10-25에 받은 본문 PDF로 다시 확인했고, 본문으로 확인한 항목에는 쪽을 붙였다.

- **Yamazaki 2023**(*ES&T* 57:4208–4218, NARO 쓰쿠바 Andosol 노지 논, Kasalath + Koshihikari, 2020년)
  - 장소: NARO 시험장(36°1′28.6″N, 140°6′25.0″E). 2020년 5–9월에 채취 (p.4209)
  - 벼와 흙은 **필지 전체에서 부분시료를 모아 혼합 시료**를 만들었다. 백미, 쌀겨, 왕겨, 뿌리, 높이별 줄기(잎 포함; 0–20/20–40/40–60/>60 cm)가 **각 n = 1**, 관개수 n = 1 (p.4209). "Rice and soil samples were collected subsamples from whole-field and made composite samples."
  - 추출에는 건중 5 g을 썼다. 정량한계(MQL)는 벼·흙 0.04–2 pg/g dw, 관개수 0.004–0.02 ng/L (p.4209, 4211)
  - 본문은 BAF·BCF·TF를 계산하지 않는다(레포의 BAF는 조직 농도 ÷ 관개수 1점)
  - 채취 일정과 시료 처리 상세는 본문이 SI로 미룬다(p.4209: "Details on the sampling campaign and sample preparation are summarized in the SI"). 다음은 SI에만 있어 이번에 재확인하지 못했다†: 뿌리를 수돗물로 충분히 씻고 Milli-Q로 헹굼(피막 제거·탈착 단계 없음), **식물체 전체를 70 °C에서 1주 말린 뒤** 기관 분리, 제현기 → 현미 도정(백미:현미 86–90%), 현미 미분석, 이앙·수확일 (SI p.S2–S3)
- **Kim 2019**(*Sci. Total Environ.* 671:714–721, 한국 논 30필지, 2016년)
  - 수확기(2016년 10월 6–18일)에 5개 지역(A–E) 30필지에서 흙(n = 30), 공극수(n = 27), 현미(n = 30)를 채취했다. E 지역은 공극수가 모자라 1점만 받았다 (p.715)
  - **필지당 벼 1포기**(*O. sativa* subsp. *japonica*, 품종 미기재). 낟알을 −30 °C에서 동결건조하고 도정기(rice-polishing machine)로 왕겨를 벗겨 **현미**로 만들었다. 흙은 뿌리 옆을 삽으로 떴다 (p.715)
  - 공극수: 지름 200 mm × 길이 300 mm PVC 원통을 흙에 박고 뚜껑을 덮어 **2일** 둔 뒤 안에 고인 물을 받았다. 500 mL를 GF/F(0.45 µm)로 걸렀다 (p.715)
  - 백미 비교용은 부산 슈퍼마켓에서 산 현미 1종을 도정한 것 (p.715). 현미·백미 2 g을 Mini-mill(Fritsch)로 분쇄 (p.716)
  - 검출한계 미만은 **0으로 처리**했다. 검출한계는 흙 0.01–0.20 ng/g dw, 공극수 0.16–1.29 ng/L, 현미·백미 0.03–0.71 ng/g (p.716). 흙에는 dw를 붙였지만 **현미 농도의 건물/생체 기준은 적지 않았다**(현미는 동결건조 뒤 분석)
  - 뿌리와 지상부는 분석하지 않았다
- **Liu 2023**(*Sci. Total Environ.* 858:159826, 수경 유묘, Nanjing 5055)
  - 25일 키운 유묘, 영양액 pH 5.6–5.8, 낮 30 °C 14시간 / 밤 25 °C 10시간 (p.2)
  - 레포가 쓰는 세포 하 분획 시험(§2.3.3)은 농약 1종 1 mg/L, 72시간 노출이고 "나머지 채취 과정은 2.3.2와 같다". 2.3.2의 채취 과정은 **탈이온수로 3번 헹군 뒤 아세토니트릴로 빠르게 헹궈** 뿌리 표면의 농약을 지우고, 여과지로 물기를 닦은 다음 뿌리·줄기·잎을 나누는 것이다 (p.2–3). 표면 탈착 단계가 있는 유일한 자료다
  - 분리한 조직을 달아 기록한 뒤, 90 kPa 진공 침투로 아포플라스트를 먼저 뽑고, 심플라스트를 4000 r/min(세포벽)과 10,000 r/min(소기관/가용 분획)으로 원심 분리했다 (p.3)
  - **Table S3의 분획 질량비는 대조구 분획을 동결건조해 단 건물 비율이다** (p.3: "The cell walls, organelles, and soluble fractions of the control group were lyophilized, weighed and recorded to calculate the mass ratio, as shown in Table S3"). "All fresh weight samples were recorded"라는 문장은 반감기 시험(§2.3.1) 단락에 있다

### 1.10 Kim et al. 2001, *New Phytol.* 150:223–229 (Shizukuishi FACE 1998–1999, Akitakomachi)

Kim 2003과 같은 시험의 앞선 두 해다. 레포는 이 논문의 Table 1(뿌리·전체 건물중)을 `raw_si/rice_organ_biomass_literature.csv`에 옮겨 쓰고, Table 1의 12개 값은 원문과 모두 일치한다.

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 장소·연도 | Shizukuishi Rice FACE(시설 상세는 Okada et al. 2001). FACE 링 4개 + 대조 논 4개, 4블록. 1998, 1999 | 224 | "A full description of the Rice FACE facility is provided by Okada et al. (2001)" |
| 육묘·이앙 | 흐르는 물에서 발아, 유근이 나오자 비료 함유 암면 매트 트레이에 파종, 플라스틱 챔버에서 육묘. 출아 후 14일(1998)/23일(1999)에 3본씩 손 이앙(5월 21일 / 5월 20일) | 224 | "Fourteen (1998) and 23 (1999) d after emergence, seedlings were hand-transplanted in groups of three" |
| 재식 | 17.5 × 30 cm, 19.05 hills m⁻², 포기당 3본. 시험 포기는 기계 이앙한 보호구로 둘러쌌다 | 224 | "(equivalent to 19.05 hills m–2)" |
| 물관리 | 전 기간 담수, 7월 중순 5일 중간낙수, 수확 10일 전부터 낙수 | 224 | "except for a 5 d summer drainage in mid-July and from 10 d before harvest" |
| 채취 시기 | MN: 1998년 25, 53, 81, 109, 131 DAT, 1999년 32, 62, 88, 105, 123 DAT. 분얼 중기, PI, 출수, 등숙 중기, 성숙에 맞췄다. 1999년 HN은 63, 89, 124 DAT, LN은 61, 124 DAT | 224 | "chosen to coincide as closely as possible with the mid-tillering, panicle initiation (PI), heading, mid-ripening and grain maturity" |
| 회당 포기 수 | 1998년 4포기, 1999년 6포기(MN은 1998년 3곳, 1999년 2곳에서 모두 12포기) | 224 | "Four and six hills were sampled for each sampling in 1998 and 1999, respectively." |
| 포기 선정 | 이웃 포기의 교란을 최소화하도록 골랐고, 처음 두 번 채취한 자리는 보호구 예비 포기로 보식했다(보식 포기는 채취 안 함) | 224 | "hills were replaced with spare hills from the borders; these were not sampled" |
| 뿌리 | 포기마다 흙 블록 **폭 30 × 길이 17.5 × 깊이 20 cm**를 파냈다(Kim 2003은 15 cm). 포기의 1/2 또는 1/3만 흐르는 물로 흙과 이물질을 씻고 뿌리 건물중을 쟀다 | 224–225 | "a block of soil 30 cm wide, 17.5 cm long and 20 cm deep around each individual hill was removed" |
| 기관 분리 | 살아 있는 잎, 고사 잎, 줄기(잎집 포함), 이삭(있을 때), 뿌리. **떨어진 잎몸 처리는 보고 안 함** | 224 | "Hills were separated into living and dead leaf tissue, stems (including leaf sheath), panicles (when present) and roots." |
| 건조·분쇄 | 강제송풍 오븐 **80 °C, 1주**, 기관별. 질소 분석용으로 0.5 mm 체 분쇄 | 225 | "after drying at 80°C in a forced air oven for 1 wk. After milling (0.5 mm mesh)" |
| 수량 | 성숙기 LN·HN 18포기(1998)/20포기(1999), MN 54포기(1998)/60포기(1999). 이삭 수, 임실 영화 수, 낟알 질량. 수량 = 임실 낟알 건물중 | 225 | "Grain yield was expressed as the dry mass of filled grains." |
| 낟알 1개 질량 | Table 2: 대기 CO₂ LN 25.93, MN 24.15, HN 23.64 mg(천립중 23.6–25.9 g에 해당). 연도는 적지 않았다 | 227 | "Individual grain mass (mg)" |
| Table 1의 연도 | 표 제목에 연도가 없다. 그러나 LN·HN은 1999년에만 채취했으므로(p.224) LN·HN 값이 있는 Table 1은 1999년 값일 수밖에 없다. 표 제목의 HN "12 g N m⁻²"는 1998년 시비량이고, 1999년은 15 g이었다(p.224) | 224–225 | "In 1999 HN plants were sampled at 63, 89 and 124 DAT and LN plants at 61 and 124 DAT." |
| 생중량, 채취 시각, 피막, 생육단계 사건 날짜 | **보고 안 함** | – | – |

### 1.11 Bouman & van Laar 2006, *Agric. Syst.* 87:249–273 (ORYZA2000 매개변수화·검증 시험, IRRI)

IR72DS92(1992 건기, IR72)는 이 논문의 보정 자료 4개 시험 가운데 하나다(IRRI, 1991–1993, IR72와 IR58 계통, p.254–255). 매뉴얼이 비워 둔 시료 처리 일부를 이 논문이 채운다.

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| 반복 | 모든 시험 4반복. 관측값은 4반복 평균 | 255 | "All experiments had four replicates" |
| 육묘·재식 | 12일묘, 포기당 5본, 25 hills m⁻²(매뉴얼 입력값과 같다) | 255 | "Twelve-day-old seedlings were transplanted at 5 seedlings per hill and 25 hills per square meter." |
| 채취 | 생육 중 순차 채취, **회당 14포기** | 255 | "Sequential crop samples were taken during the growing season from 14 hills" |
| 기관 분리 | LAI와 **녹색 잎, 고사 잎**, 줄기, 이삭의 건물중 | 255 | "biomass of green leaves, dead leaves, stems, and panicles" |
| 수량 | 수확 때 낟알 1개 무게를 포함한 수량 구성요소를 쟀다. 값은 논문에 없다 | 255 | "including individual grain weight" |
| 건조 온도, 뿌리, 떨어진 잎몸, 잎집 배정 | **보고 안 함** | – | – |

### 1.12 Okada et al. 2001, *New Phytol.* 150:251–260 · Hasegawa et al. 2017 본문, *Sci. Rep.* 7:14858

둘 다 시료 처리 절차는 싣지 않는다. Okada는 재배 이력을 Kim 2001로, Hasegawa는 실험 절차를 Okada·Kim(Shizukuishi)과 Liu·Yang(Wuxi)으로 미룬다.

| 항목 | 내용 | 쪽 | 원문 인용 |
|---|---|---|---|
| Shizukuishi 위치·해발 | Iwate현 Shizukuishi(39°38′N, 140°57′E), **해발 약 200 m**. 논 하나는 100 m × 30 m, FACE 링은 지름 12 m 팔각형(유효 면적 약 80 m²). 대조구는 FACE 링에서 90 m 이상 | Okada 252 | "It is situated at an altitude of about 200 m" |
| 이앙·물관리 | 두 FACE 시험 모두 4–5엽기에 이앙, 수확 10–15일 전까지 담수 | Hasegawa 10 | "transplanted at 4–5 leaf age and grown under flooded conditions until 10–15 d before harvest" |
| 재식 | Shizukuishi 19, Wuxi 24 hills m⁻², 포기당 3본(Yang 2006 원문의 17.5 × 30 cm는 19.05) | Hasegawa 10 | "The planting density was 19 and 24 hills m−2" |
| 모델러에게 준 자료 | FACE는 보정 자료(Shizukuishi 1999, Wuxi 2002)를 줬다고만 쓴다. **개화·성숙 날짜를 줬다고 명시한 것은 SPAR 챔버 시험뿐이다** | Hasegawa 10–11 | "received all required crop management, soil and weather data, phenology dates (anthesis and maturity)" |

---

## 2. 비교표

"–"는 해당 없음, "NR"은 보고 안 함이다. †는 SI에만 있어 이전 감사에서 인용한 값(이번에 재확인 못 함)이다.

| 논문 | 재배·재식 | 채취 단위·반복 | 뿌리 채취·세척 | 기관 분리(잎집 / 고사엽) | 건조 | 생중량 | 낟알·수량 | 엽면적 |
|---|---|---|---|---|---|---|---|---|
| Kim 2001 | 논, 19.05 hills m⁻², 3본 | 4포기(1998)/6포기(1999) × 2–3곳, 보호구 보식 | 30×17.5×**20** cm 블록. 1/2–1/3 포기만 흐르는 물로 세척 | 잎집→줄기 / 살아 있는 잎·고사 잎 분리, 탈락 잎몸 NR | 80 °C 강제송풍 오븐, 1주 | NR | 임실 낟알 건물중(18–60포기), 낟알 1개 23.6–25.9 mg | NR |
| Kim 2003 | 논, 19.05 hills m⁻², 3본 | 4–6포기 × 1–3곳/구, 4블록, 보호구 보식 | 30×17.5×15 cm 블록. 1/2–1/6 포기만 흐르는 물로 세척, 나머지는 지상부:뿌리 건물중 비로 추정. 체 NR | 잎집→줄기 / 녹색·고사 잎몸 분리, 탈락 잎몸 NR | 80 °C 강제송풍 오븐, 1주 | NR | 임실 영화 건물중(10–60포기). 탈곡·도정 NR | 포기 절반, 방법 NR |
| Sasaki 2005 | 논, 19.05 hills m⁻², 3본 | 4포기(¹³C 공급 포기), LAI 16포기 | 흐르는 물 세척 후 동결건조. 부피·체 NR | 잎집→줄기(줄기 = 잎집 + 稈) / 구분 NR | −80 °C 보관 후 동결건조 | NR | NR | 방법 NR |
| Yang 2006 | 논, 24 hills m⁻²로 기재(산술 19.05), 3본 | 평균 줄기 수 5포기/소구, 보호구 보식 | 뿌리 NR | 잎집→줄기 / 녹색·고사 분리(표에서 합쳤는지 NR) | 80 °C 오븐, 항량 | NR | 2 m², 14% 수분 생중량 기준. HI = 이삭 비율 | 2/5포기, 방법 NR |
| Gao 2021 | 논, 20 hills m⁻², 5본 | 3지점, 약 10일 간격, 9–10회. 포기 수 NR | 분리했다고만 씀. 방법·값 NR | 잎집 NR / 녹색·고사 분리(고사엽 값은 미제시) | 80 °C 오븐, 항량 | NR | 1 m² × 6, "dry grain yield". 수분 기준 NR | 잎 길이 × 너비 × 0.75 |
| IR72DS92(매뉴얼 + Kropff 1993·1994a·1995 + Bouman & van Laar 2006) | 논, 25 hills m⁻², 트레이 12일묘 5본 | 12포기(1995 책)·12–14(1994a)·14(Bouman 2006)/회, 4반복 분할구. 측정 기관 잎몸·줄기·이삭 | 뿌리 관측 없음 | NR / 녹색·고사 잎 분리(WLVG·WLVD) | NR | NR | WSO = 이삭. 낟알 1개 무게 측정(값 미게재). 모델 WRR14는 14% | NR |
| Tang 2026 | 포트(2.5 kg, 20본), 3반복 | 매월. 회당 본수 NR | 탈이온수 헹굼. 횟수·피막 NR | 잎집 NR / NR. chaff·endosperm 정의 NR | −80 °C 동결건조 → 분말 | 분리 직후 칭량(값 미공개) | 정의·도정 NR | – |
| Li 2025 | 농가 논. 재식 NR | 3반복 × 부분시료 5(20×20 m) | 증류수 세척. 부피·피막 NR | 방법 "잎(줄기 포함)"이지만 표는 분리 / NR | 동결건조 → 전동 분쇄 | NR | grains·paddy rice라는 용어의 정의 NR | – |
| Yamazaki 2023 | Andosol 노지 논 | 필지 전체 부분시료의 혼합 1점/조직/품종 | 수돗물 → Milli-Q, 피막 제거 없음† | 높이 구간(잎 포함), 잎집·잎몸 미분리 | 70 °C 1주(전체 건조 후 분리)† | NR | 왕겨/쌀겨/백미(현미 미측정†) | – |
| Kim 2019 | 농가 논 30필지 | 필지당 1포기 | 미분석 | 미분석 | 낟알 −30 °C 동결건조 | NR | 현미(도정기로 왕겨 제거), 농도 기준 미기재 | – |
| Liu 2023 | 수경 유묘 | n = 3 | 탈이온수 3회 + 아세토니트릴 헹굼 | 가위로 분리 | 분획은 동결건조(Table S3 질량비) | 조직은 분리 후 칭량 | – | – |

---

## 3. 실험 파트를 위한 권장 체크리스트

각 항목에는 (a) 그렇게 한 논문, (b) 그 항목이 메우는 레포의 공백을 붙였다. 원문에 근거가 없는 수치는 넣지 않았다. 논문끼리 다른 곳은 선택지와 출처를 나란히 적었다.

> **(b) 항은 2026-12-02에 개정 4 기준으로 갱신했다.** (a) 항(논문이 무엇을 했는지)은 바뀌지 않았다. 항목 1–25는 번호를
> 그대로 두고 내용만 고쳤고, 개정 2a–4에서 새로 생긴 요구사항은 26–31번(H·I절)으로 붙였다.

**우선순위** — 여력이 한정될 때 이 순서로 한다. 근거는 §0의 밴드 표다.

| 순위 | 무엇 | 체크리스트 항목 | 무엇이 줄어드는가 |
|---|---|---|---|
| 1 | 같은 포기에서 기관별 건물중 + LAI + 생육단계 사건일 (품종별 ORYZA 작물 세트) | 1, 2, 3, 5, 6, 10, 18, 24 | 짚·현미 밴드의 1위 입력 |
| 2 | 기관별 생중량과 건물중을 같이 재서 θ_fw의 계절 경로 | 11, 23 | 뿌리 밴드 1위(단쇄), 모든 기관의 질량 기준 |
| 3 | 이삭을 단계적으로 분리(이삭축 / 왕겨 / 현미 / 백미 + 쌀겨), 등숙기 시계열 | 9, 9-1 | 출처가 없는 이삭축, 현미 경로·시기 |
| 4 | 뿌리 표면·세포벽·막 분획을 질량 수지와 함께 | 16 | K_cw 대 K_PL 균형(5–200배 차이) |
| 5 | 기관 조성(조단백·인지질·세포벽·리그닌)을 단계별로 | 28 | 뿌리 f_cw(PFBS 1위), 잎 f_cw |
| 6 | 논물·공극수 시계열과 깊이별 토양 | 29, 30, 31 | 장쇄·PFOS 세 기관 모두의 1위, 단쇄의 열린 문제 |

### A. 채취 설계

1. **채취일과 생육단계 사건일을 따로 기록한다.** 이앙일, 유수형성기, 출수기(Yang의 정의: 50% 출수), 개화기, 성숙기를 채취일과 별도로 적는다.
   - (a) 사건 날짜를 보고한 것은 Sasaki 2005(PI 약 54 DAT, 출수 78 DAT), Gao 2021(Table 2의 단계 기간), IR72DS92(이앙·PI·개화·성숙 DOY)뿐이다. Kim 2003, Yang 2006, Tang, Li는 채취일에 단계 이름만 붙였다.
   - (b) 레포는 Kim 1999 채취일의 단계 이름이 실제 사건보다 8–10일 늦다는 것을 Sasaki 2005로 뒤늦게 알았다(FACE 비교,
     `validation/oryza2000_kim_face_phenology.py`). Yang과 Li에는 날짜가 아예 없어서 모델의 DVS에 시료를 끼워 맞춰야 했다.
     ORYZA의 발육속도 보정(DRATES)도 이 날짜들을 입력으로 요구한다(매뉴얼 p.161, 164).
   - (b-갱신) 현재 기본 시나리오는 **출수일과 수확일을 DRATES 방식으로 품종마다 따로 보정**해서 쓴다(Kasalath 08-03,
     Koshihikari 08-11; `src/site_scenario.py`). 그래서 이 두 날짜는 이미 모델에 들어가 있고, **없는 것은 그 사이**다:
     이앙·유수형성기·개화기·성숙기의 실제 날짜가 있어야 DVR(DVRJ·DVRI·DVRP·DVRR) 네 개를 품종별로 보정할 수 있다.
     지금은 IR72의 DVR을 쓰고 출수·수확만 맞춘 상태이고, 작물 세트가 짚·현미 밴드의 1위 입력이다(§0).
2. **포기 선정 기준을 정하고 기록한다.**
   - (a) 논문마다 방식이 다르다. Yang 2006은 소구 여러 곳에서 100포기의 줄기 수를 세어 평균 줄기 수를 가진 5포기를 골랐다. Kim 2003은 구당 1–3곳에서 4–6포기를 골랐고 이웃 포기의 교란을 최소화했다. Sasaki 2005는 4포기다. 보호구 포기를 빼고 채취 자리를 보호구 포기로 보식한 것은 Kim과 Yang 둘 다다.
   - (b) 회당 포기 수가 보고되지 않은 자료(Gao, Tang, Li)는 분산을 해석할 수 없다.
3. **포기 간격, 줄 간격, 포기당 본수를 모두 적고 계산한 hills m⁻²를 함께 적는다.**
   - (a) Yang 2006은 17.5 × 30 cm 간격을 24 hills m⁻²라고 적었는데 계산하면 19.05다. 간격과 밀도를 둘 다 적어야 이런 불일치를 잡을 수 있다.
   - (b) 포기당 무게를 m² 단위로 바꾸려면 필요하다. 모델 드라이버는 kg/hill, ORYZA는 kg ha⁻¹이다.
4. **채취 시각을 기록한다.**
   - (a) 어느 논문도 보고하지 않았다.
   - (b) 아래 7번의 생중량을 θ_fw 계산에 쓸 것이므로, 같은 조건에서 비교할 수 있게 시각은 남겨 둔다. 시간대를 어떻게 정할지는 원문 근거가 없으니 팀이 정한다.
5. **모든 기관의 무게와 LAI를 같은 날, 같은 포기에서 잰다.**
   - (a) ORYZA 매뉴얼은 분배계수를 추정할 때 이를 요구한다(p.164). Kim, Yang, Sasaki는 같은 포기의 일부에서 엽면적을 쟀다.
   - (b) 기관 분배(잎/줄기/이삭)는 레포가 생장 드라이버를 검증하는 핵심 지표다(Wuxi 분배 검증,
     `validation/oryza2000_wuxi_partitioning.py`).
   - (b-갱신) 같은 날 같은 포기의 기관 무게 + LAI가 있어야 **분배표(FLVTB·FSTTB·FSOTB)와 SLA를 품종별로 추정**할 수 있다
     (매뉴얼 p.164). 이것이 §0 표에서 짚·현미 밴드의 1위인 작물 세트를 만드는 자료다. 현재 레포가 범위 끝으로 쓰는 자포니카
     세트(Gao 2021, Wu 2022 4곳, Artacho 2011, Lu 2020 4곳; `src/crop_sets.py`)는 모두 **다른 품종·다른 지역**이다.

### B. 기관 분리

6. **잎몸을 녹색과 고사로 나눠 칭량한다.**
   - (a) Kim 2003, Yang 2006, Gao 2021, IR72DS92(WLVG/WLVD)는 나눴고, Sasaki, Tang, Li는 나누지 않았다.
   - (b) 매뉴얼은 고사엽을 재지 않으면 개화 후 감소를 반영할 수 없다고 쓴다(p.172). 모델의 잎 노화 손실 항도 이 비율에 기댄다.
   - (b-갱신) Shizukuishi 비교의 판정이 **고사엽을 어떻게 읽느냐에 따라 갈린다**: 관측된 고사 비율을 "탈락분을 잃은 하한"으로
     읽으면 ORYZA2000 포트가 더 좋고, "전부 부착(하나도 안 떨어짐)"으로 읽으면 두 드라이버를 구별할 수 없다. Kim 2003이
     어느 쪽인지 쓰지 않아 레포는 **두 판정을 모두 출력**한다(`validation/oryza2000_kim_face_phenology.py`). 7번이 이 갈림을 닫는다.
7. **떨어진 잎몸을 가능하면 수거해서 별도 항목("탈락 잎몸")으로 칭량한다.**
   - (a) **어느 논문도 하지 않았다.** 탈락 잎몸을 어떻게 처리했는지조차 보고한 논문이 없다.
   - (b) 레포는 Kim 2003의 고사엽 값을 "탈락분을 잃었으므로 하한"으로 해석하지만, 원문에는 그런 말이 없다(§4의 4번). 따로 수거한 값이 있어야 이 해석을 검증할 수 있다. 수거 방법(그물, 수면 수거 등)과 면적은 원문 근거가 없으므로 팀이 정해서 기록한다.
   - (b-갱신) 이 값은 지금 모델에서 **스위치 하나**에 그대로 걸린다. 수확 관측 연산자(`src/harvest.py`)는 ORYZA의 잎 사멸
     속도로 고사엽을 복원해 잎과 짚에 넣는데, 기본은 `dead_leaf_attached=1`(벼는 고사한 잎몸을 떨구지 않는다)이고
     `0`(전부 유실)은 민감도로만 돌린다. 탈락 잎몸을 따로 잰 값이 있으면 이 스위치가 **측정값으로 대체된다.**
     PFAS 쪽에서 중요한 이유는, 고사엽이 짚 농도의 분모(질량)와 분자(그 안에 남은 PFAS)에 동시에 들어가기 때문이다.
8. **잎집은 줄기에 넣고, 그렇게 했다고 기록한다.** 여력이 있으면 잎집과 稈을 따로 달아 합산값도 함께 남긴다.
   - (a) Kim 2003, Yang 2006, Sasaki 2005("Stem includes leaf sheath and culm")가 그렇게 했고, ORYZA도 줄기와 잎집을 함께 다룬다(p.37). Gao, Tang, Li, IR72DS92는 잎집을 어디에 넣었는지 보고하지 않았다.
   - (b) 모델의 줄기 구획과 짚(straw = 줄기 + 잎)을 이 정의에 맞출 수 있다.
9. **이삭을 단계적으로 나눈다:** 이삭 → 이삭축(rachis) / 정조(rough rice) → 임실·불임 → 왕겨 / 현미 → 도정 → 백미 / 쌀겨. 단계마다 무게를 단다.
   - (a) 논문마다 다른 부위를 냈다. Kim 2003은 임실 영화 건물중, Yang 2006은 14% 수분 수량, Gao 2021은 "dry grain yield"(정의 없음)다. Yamazaki†는 왕겨/쌀겨/백미로 나눴고(백미:현미 86–90%), Kim 2019†는 현미다. Tang의 chaff/endosperm과 Li의 grains/paddy rice는 정의가 없다. 이삭축을 따로 단 논문은 없다.
   - (b) 레포의 "낟알"은 데이터셋마다 다른 부위다(감사 §2.1). 모델의 낟알 결합계수는 현미 조성을 쓰지만 ORYZA의 WSO는 왕겨를 포함한 이삭 전체다. 현미 질량과 백미 질량이 둘 다 있어야 서로 비교할 수 있다.
   - (b-갱신) 개정 2a부터 모델의 낟알은 **현미**이고(`grain_basis="brown"`), ORYZA의 이삭 WSO를 코드에서 쪼개서 만든다
     (`src/panicle.py`): 현미 = (WSO − 이삭축) × (1 − h(t)). 이 식의 세 값이 이 항목이 메우는 공백이다.
     - **h(t), 정조 중 왕겨 비율**: 출수 시 1에서 시작해 Ansari 2017의 Nipponbare 경로를 따르고, 성숙기 값을
       0.2075(범위 0.161–0.254: Yoshida 1981 Table 1.1의 11품종 + Ansari 2017)에 맞춰 축척한다. 품종 실측값이 있으면
       범위가 바로 좁아진다.
     - **이삭축(rachis)**: `0.5 × WSO(DVS 0.95)`인데 **출처가 전혀 없다.** 범위 0–1을 그대로 돌린다(§5.3). 따로 달아 준 논문이
       한 편도 없으므로(위 (a)), 이삭축을 칭량하는 것만으로 레포에서 가장 넓은 미출처 범위가 닫힌다.
     - **백미 : 현미 비**: Yamazaki의 현미를 재구성할 때 0.88(범위 0.86–0.90)을 쓴다. 제현·도정 단계마다 무게를 달면
       이 비가 가정에서 측정값으로 바뀐다.
     - 왕겨와 이삭축은 모델에서 **물관으로 들어온 PFAS가 머무는 말단 풀**이고(현미는 사부만 받는다), `conc_dw["husk"]`로
       보고된다. 그래서 왕겨를 버리지 말고 따로 분석해야 한다(아래 9-1).
9-1. **(PFAS·신규) 등숙기 동안 이삭을 여러 번 채취해서 왕겨 / 현미 / 이삭축을 따로 분석한다.** 출수기부터 성숙기까지
    최소 3–4회(예: 출수 후 10, 20, 30일, 성숙기).
    - (a) **PFAS–벼 논문 가운데 등숙 중 이삭 기관을 나눠 시계열로 잰 것은 없다.** Yamazaki†는 수확기 1점(왕겨/쌀겨/백미),
      Tang은 5개월째 1점(chaff/endosperm), Li는 출수기부터 "낟알"만 낸다. 이삭축을 분석한 논문은 없다.
    - (b) 모델은 현미가 **사부로만** 채워진다고 본다(물관 없음: Zee 1972, Oparka & Gates 1981). 그래서 왕겨/현미 농도비가
      이 구조의 직접 시험이 된다. 지금 상태: 모델의 비는 Yamazaki 현장값과 모든 물질에서 0.45 log10 안에 들고 사슬 길이에 따라
      떨어지는 관측 경향도 맞지만(`validation/yamazaki_husk_check.py`), Choi 2018의 PFOS 비(37–47)는 Yamazaki 현장(1.4)과
      어긋난다. 또 기본 모델은 Li 2025의 단계별 낟알을 1.34 log10 과소예측하고 Kim 2019 PFOA를 −1.27 log 밑으로 낸다.
      **시기와 경로가 열린 채로 남은 유일한 이유가 이 시계열이 없다는 것이다**(`docs/HANDOFF_next_KR.md` 남은 일 2번).
10. **기관별 무게를 남겨서 짚 농도를 질량 가중으로 계산할 수 있게 한다.**
    - (a) Yamazaki†는 높이 구간의 무게를 내지 않았다.
    - (b-갱신) 레포는 더 이상 단순 평균을 쓰지 않는다. 높이 4구간을 **Tanaka 2022 Fig. 3의 층별 건물중 비율로 가중**하고,
      출수 후 10일 프로파일과 49일 프로파일을 각각 범위의 끝으로 쓴다(`docs/literature_db/tools/yamazaki_obs_from_si.py`,
      `raw_si/tanaka2022_fig3_layers.csv`). 즉 **다른 논문의 다른 품종 프로파일**을 빌려 쓰는 상태다. 같은 포기에서 높이
      구간별 무게를 달면 이 대체가 사라진다. 높이 구간을 쓸 때는 구간 경계(0–20/20–40/40–60/>60 cm)와 잎을 포함했는지를
      Yamazaki와 같은 방식으로 적어 두면 바로 비교된다.

### C. 무게와 건조

11. **기관마다, 채취 때마다 생중량과 건물중을 둘 다 잰다. 생중량은 분리 직후에 단다.**
    - (a) 생장 논문 4편과 IR72DS92는 건물중만 냈다. Tang은 분리 직후 생중량을 달았지만("The plant tissues were immediately weighed") 기관별 값은 공개하지 않았다. Yamazaki†처럼 식물체 전체를 말린 **뒤에** 나누면 기관별 생중량은 원리적으로 얻을 수 없다.
    - (b-갱신) **θ_fw 공백(개정 2a 이후).** 모델의 기관 질량 M과 결합계수 B_k는 생중량 기준이다. θ_fw는 더 이상 미출처
      고정값이 아니라 **단계별 앵커 2점을 DVS에 선형 보간한 값**이다(`params/rice_theta_stage_sourced.csv`, PREREG 7.1).
      현재 앵커(중앙값; 양 끝은 밴드로 들어간다):

      | 기관 | DVS ≤ 0.65 | DVS 2.0 | 출처의 성격 |
      |---|---|---|---|
      | 뿌리 | 0.8245 (0.761–0.888) | 0.6365 (0.506–0.767) | 유묘–영양생장기 4편 / 성숙기 포트 6편 |
      | 줄기 | 0.816 (0.726–0.906) | 0.7095 (0.645–0.774) | **줄기만 잰 자료가 없어 지상부 전체 값이 대신 들어감** |
      | 잎 | 0.731 (단일값) | 0.659 (단일값) | 분얼기 183계통 / 성숙기 지엽, 각 1점 |
      | 현미 | 0.21 (단계 없음) | | 수확기 값만 쓴다(수확 전 수분은 건물 기준 결과에 안 들어감) |

      남은 공백은 세 가지다. ① **앵커가 기관마다 2점뿐이고 그 사이가 선형이라는 것은 가정**이다. ② **줄기 전용 값이 없다.**
      ③ 잎은 앵커마다 1점이라 범위가 0이다(실제 불확실성이 0이라는 뜻이 아니다). 그리고 **성숙기 뿌리 θ는 단쇄 4물질에서
      뿌리 밴드의 1위 입력**이다(§0). 채취마다 기관별 생중량과 건물중을 둘 다 적으면 이 세 공백이 한 번에 메워진다 —
      이 체크리스트에서 비용 대비 효과가 가장 큰 항목이다.
    - 세척한 시료는 표면 물기를 어떻게 처리했는지(닦았는지, 어떻게)도 함께 적는다. 이번에 읽은 벼 논문 중 이를 보고한 것은 없다. 이전 감사에 따르면 Briggs 1982는 뿌리 물기를 blot했고, Hwang 2017은 종이타월로 가볍게 닦았다.
12. **건조 방식을 하나로 정해서 기록한다.** 논문마다 다르므로 선택지와 출처를 같이 둔다.
    - 오븐 80 °C, 1주(강제송풍): Kim 2003
    - 오븐 80 °C, 항량까지: Yang 2006, Gao 2021
    - 동결건조: Sasaki 2005(−80 °C 보관 후), Tang 2026(동결건조기 −80 °C), Li 2025(조건 보고 안 함), Kim 2019†(낟알, −30 °C)
    - 오븐 70 °C, 1주(전체 건조 후 분리): Yamazaki†

    PFAS 농도 분석용 시료를 동결건조한 것은 Tang, Li, Kim 2019다. 항량을 확인했는지도 적는다. "항량까지"는 Yang과 Gao가 썼다.
13. **저울 정밀도를 기록한다.** 어느 논문도 보고하지 않았다.

### D. 뿌리

14. **포기마다 정해진 흙 부피를 파서 뿌리를 채취하고, 그 크기와 깊이를 기록한다.**
    - (a) Kim 2003은 폭 30 cm × 길이 17.5 cm × 깊이 15 cm 블록을 팠다(줄·포기 간격과 같은 숫자). 다른 논문은 채취 부피를 보고하지 않았고, Yang 2006은 뿌리를 다루지 않았다.
    - (b) 레포의 논 뿌리 질량 기준값은 Kim 자료에서 나왔다. 블록보다 깊은 곳의 뿌리가 빠지는지는 원문이 말하지 않으므로(레포는 "하한"으로 해석) 깊이를 꼭 남긴다.
15. **뿌리 세척 방식(물 종류, 체 눈금, 횟수)을 기록한다.**
    - (a) 흐르는 물: Kim 2003, Sasaki 2005. 탈이온수: Tang. 증류수: Li. 수돗물 후 Milli-Q: Yamazaki†. 탈이온수 3번 + 아세토니트릴: Liu†. 체 눈금은 **아무도 보고하지 않았고**, 헹굼 횟수를 쓴 것은 Liu†뿐이다.
    - (b) 세척 강도에 따라 미세근 손실과 표면 흙 잔류가 달라지고, 뿌리 건물중과 PFAS 농도가 같이 움직인다.
16. **(PFAS) 철·망간 피막 제거 단계를 추가하되, 제거 전 시료도 같이 분석한다.**
    - (a) 이번에 본 논문과 이전 감사의 데이터셋 **어디에도** 피막 제거는 없다. 탈착 단계가 있는 것은 Liu 2023†의 아세토니트릴 헹굼뿐이다.
    - (b-갱신) 레포는 뿌리 농도에 표면·피막의 PFAS가 섞여 있다는 문제를 그대로 안고 있고, 개정 4에서 그것이 **숫자로
      드러났다.** 세포벽 흡착 K_cw를 출처 있는 값으로 바꾼 뒤(Makselon 2019 이탄 상한 + Sörengård 2020 식물 유래 기질
      하한의 기하평균; PFOA 2.19, PFOS 4.15 L/kg) 세포 이하 분획 자료와 맞춰 보니, **관측된 세포벽 비율(0.29–0.72)이
      모델의 (1−θ)·f_cw·K_cw / B_root (0.003–0.11)보다 5–200배 컸다.** 자료 4건(Guo, Liu, Yu, Wang) 11물질이 모두 같은
      쪽이었다(`docs/kcw_side_project/RESULT_KR.md`, `validation/kcw_predict_record.py`; 아무것도 적합하지 않았다).
      Liu 2023은 뿌리 PFAS의 **81.5–91.2 %가 표면 흡착 분획**이라고 보고한다. 즉 지금은 "세포벽이 과소평가되었는지"와
      "분획할 때 표면·막의 PFAS가 세포벽에 섞였는지"를 **구분할 수 없다.**
    - (b-갱신) 그래서 필요한 것은 피막 제거 하나가 아니라 **질량 수지를 맞춘 3분획**이다(같은 글 §3이 꼽은 두 측정):
      ① 표면 흡착(탈착액로 벗겨낸 분획) ② 세포벽(알코올 불용성 잔사, AIR) ③ 막·세포 내. 세 분획의 **질량과 PFAS 양을 모두
      달아서 합이 전체 뿌리와 맞는지 확인한다.** 여기에 ④ 벼 뿌리 세포벽(AIR)의 PFAS 등온선을 pH 6–7에서 따로 재면 K_cw의
      크기가 측정값으로 정해진다. 단쇄(PFBA–PFHpA)는 pH ≥ 5.8에서 잰 식물 유래 기질 값이 없어 **상한이 아예 없는 상태**다.
    - 피막 제거 시약과 조건, 탈착액은 이 문헌들에 근거가 없으므로 팀이 따로 정한다. 같은 뿌리를 둘로 나눠 제거 전과 제거 후를 모두 분석하면 기존 자료(전부 미제거)와도 비교할 수 있다. 모델에는 표면 흡착 항(`K_surf`)이 이미 있지만 **0(꺼 둠)** 이다 — 피막을 제거한 데이터셋이 하나도 없어 식별되지 않기 때문이다(`docs/ASSUMPTIONS.md`). 16번이 이 항을 켤 수 있게 하는 유일한 자료다.
17. **지상부:뿌리 비는 건물중 기준으로 적는다.**
    - (a) Kim 2003이 건물중 비를 썼다.
    - (b) 생중량 비를 쓴 자료(Nada 2018, 감사 §1.4)와 섞이지 않게 하기 위해서다.

### E. 엽면적

18. **녹색 잎만 재고, 측정 방법을 기록한다.**
    - (a) Gao 2021은 잎 길이 × 너비 × 0.75(형상계수)로 계산했다. Kim, Yang, Sasaki는 녹색 잎면적을 쟀지만 기기를 밝히지 않았다.
    - (b) 생장 드라이버의 LAI·SLA를 검증할 때 쓴다.

### F. PFAS 분석용 처리

19. **세척수 종류와 헹굼 횟수를 기록한다.**
    - (a) 탈이온수: Tang. 증류수: Li. 수돗물 후 Milli-Q: Yamazaki†. 탈이온수 3회 후 아세토니트릴: Liu 2023(수경). 흙에서 키운 벼의 조직 헹굼 횟수를 보고한 PFAS–벼 논문은 없다.
    - (b) 데이터셋끼리 뿌리·지상부 표면 오염 수준을 비교할 수 있다.
20. **채취 기구와 용기를 정해 둔다.**
    - (a) Tang은 전 과정에 폴리프로필렌 재질을 쓰고 용기를 Milli-Q 물로 미리 씻었다(SI Text S2). Li는 PP 봉지에 넣어 아이스백으로 바로 운반했다. Tang은 조직을 PE 봉지에 밀봉해 동결건조했다.
21. **건조·분쇄·분석량을 정한다.**
    - (a) 동결건조 후 분말화한 것은 Tang과 Li(Li는 전동 분쇄기), 2 g 분쇄는 Kim 2019(Fritsch Mini-mill)다. 추출에 쓴 양은 Tang이 분말 1 g + 메탄올 5 mL, Li가 1 g + 아세토니트릴 6 mL(SI)다.
22. **보관 조건을 기록한다.**
    - (a) Sasaki는 분리 즉시 −80 °C에 넣었다가 동결건조했고, Tang은 토양을 −20 °C에 두었다. 분말 보관 조건은 Tang과 Li 모두 보고하지 않았다.
23. **농도는 건중으로 보고하되, 같은 시료의 생중량과 건물중을 남긴다.**
    - (a) Tang과 Li는 건중 기준이다.
    - (b) 모델은 생중량 기준(B_k, M)이므로 건중 → 생중량 환산에는 같은 시료의 θ_fw가 필요하다(11번).
    - (b-갱신) 모델과 관측의 비교는 **건중 기준**으로 한다(수확 관측 연산자 `src/harvest.py`가 `conc_dw`·`baf_final_dw`를
      낸다). 그래도 내부 계산이 생중량이라 **채취 단계의 θ**가 필요하다: 환산에 쓰는 θ가 그 시료의 생육단계 값이어야 한다
      (11번의 단계별 앵커). 그러므로 농도와 생중량·건물중을 **같은 시료 번호로** 묶어 둔다.

### G. 수량

24. **수량은 수확 면적이나 포기 수, 원시 무게와 함께 오븐 건조 기준과 14% 수분 기준을 둘 다 남긴다.**
    - (a) Kim 2001·2003은 임실 낟알 건물중(Kim 2001은 18–60포기, Kim 2003은 10–60포기), Yang 2006은 2 m²·14% 생중량 기준, Gao 2021은 1 m² × 6에 수분 기준 미상이다. ORYZA의 WRR14는 낟알 건물중 / 0.86이다(매뉴얼 p.74).
    - (b) 수확지수의 정의도 논문마다 다르다. Yang의 HI는 이삭 비율이다. 그래서 낟알 질량과 이삭 질량을 둘 다 남긴다.
25. **천립중과 임실률은 선택 항목이다.**
    - (a) 값을 실은 것은 Kim 2001 Table 2(낟알 1개 23.6–25.9 mg)뿐이고, Bouman & van Laar 2006은 쟀다고만 썼다. 측정법(몇 립을 어떤 수분에서 달았는지)까지 보고한 논문은 없다. Kim 2003은 임실 영화 수를 세었다.

### H. 증산·사부 — 수송 상수 (개정 2a 이후 신규)

아래 상수들은 지금 모델이 **벼가 아닌 작물이나 한 번의 측정**에 기대고 있는 곳이다. 위 A–G의 채취와 같은 날에 붙이면 된다.

26. **기관별 증산 분배를 잰다: 지엽·잎집+稈·이삭의 몫.** 생육단계마다(최소 출수기와 성숙기) 잰다.
    - (a) **벼 이삭의 증산 몫을 단계별로 잰 자료는 찾지 못했다.** 현재 쓰는 값은 Sugimoto 1973·1975(잎집+稈 0.29,
      범위 0.22–0.36), 출수기 이삭 0.21(0.09–0.33: Sugimoto, Roberts & Batchelor 1983, Takahashi & Kurata 2007),
      성숙기 이삭 0.07(0–0.14: Sugimoto 1973 Table 2)이고 그 사이는 DVS에 선형(가정)이다.
    - (b) 기본 구성(`shoot="redistributed"`)에서 **각 기관은 자기 증산이 실어 온 PFAS를 그대로 가진다**(retention 1).
      그래서 이 몫이 짚의 높이별 농도와 왕겨 농도를 직접 정한다. 밴드 기여는 **짚에서 크다**: 잎집+稈 몫은 3–4위,
      출수기 이삭 몫은 3–5위다(현미에서는 상위 5개 안에 거의 안 들어온다 — 개정 2a의 예상 E23은 "이삭 몫이 현미 밴드를
      끌 것"이라고 적었고 **빗나갔다**. 현미는 작물 세트가 끈다). 성숙기 이삭 몫의 범위는 0을 포함한다(= 이삭이 증산을 전혀
      안 할 가능성을 배제하지 못한다).
    - 측정 방법은 이 문헌들에 근거가 없다. 팀이 정해 기록한다(기관 봉지 씌우기 + 중량 감소, 수액 흐름, 기관별 가스교환 중 택일).
27. **낟알 건물 1 kg을 채우는 사부 수액량(T_C,Ph)을 재면 가장 약한 앵커가 바뀐다.**
    - (a) 현재 값 5.88 L/kg(범위 4.68–7.08)은 **Hayashi & Chino 1990 Table 1 한 편**이고, 왜성 수경 품종 1종을 한 단계에서
      잰 것이다. 사부 수액을 벼 포장에서 받은 자료는 레포에 없다.
    - (b) 모델에서 현미로 가는 PFAS는 **전량 사부**로 들어온다(9-1). 그 양이 `낟알 건물 증가량 × T_C,Ph × 사부 농도`이므로
      이 상수가 현미 농도에 1차로 곱해진다. 현미 밴드에서 **11물질 모두 3–4위**이고, 짚 밴드에는 전혀 들어오지 않는다
      (= 현미에만 듣는 입력이라, 현미 예측을 고치려면 여기부터다).
    - 같은 사부 쪽 상수 **φ**(잎에서 뿌리로 되돌아가는 사부 수량 ÷ 증산량)는 0.057(0.014–0.10)인데 출처가 **보리** 한
      편씩이다(Jiang 2003 Fig. 7A ~ Windt 2006). 벼의 영양생장기 수분 수지를 한 번 닫으면 대체된다. 짚·현미 밴드에서
      **짚은 11물질 모두에서 2–3위**, 현미는 PFHxA 이상에서 2–3위다(각 칸에 기록된 상위 5개 안의 순위).
28. **기관 조성을 단계별로 분석한다: 조단백(N × 6.25), 인지질, 세포벽(NDF 또는 알코올 불용성 잔사), 리그닌 비율.**
    - (a) 조성을 벼에서 단계별로 낸 자료가 없어 레포는 서로 다른 논문의 값을 조합해 쓴다(`params/rice_composition_sourced.csv`).
    - (b) 결합계수 B_k = θ + (1−θ)·(f_prot·K_prot + f_PL·K_PL + f_cw·K_cw)가 이 세 분율로 만들어진다. 지금 **물리적 경계를
      그대로 범위로 쓰는 칸**이 남아 있다: 뿌리 f_cw 0.11–0.94(하한만 측정), 잎 f_cw 0.0–0.90(**벼 잎몸 자료를 못 읽었다**),
      뿌리 리그닌 비율 0–1. 뿌리 f_cw는 PFBS 뿌리 밴드의 1위 입력이다. 질소는 이미 재는 논문이 많으므로(Kim, Yang: 0.5 mm
      분쇄 후 micro-Kjeldahl) **추가 비용이 작은 항목**이다.

### I. 노출측 시료 — 물과 토양 (개정 3 이후 신규)

식물만 채취하면 닫히지 않는 열린 문제가 있다. 단쇄 5물질(PFBA, PFHxA, PFHpA, PFOA, PFBS)은 현장 토양이 허용하는 어떤
선형 평형 Kd로도 수확 후 토양 농도가 설명되지 않는다(−0.33 ~ −0.51 log10; `validation/site_kd_check.py`, PREREG 10.6).
아래가 그 판정을 가능하게 하는 자료다(`docs/HANDOFF_next_KR.md` 남은 일 1번).

29. **시즌 중 논물과 공극수를 시계열로 받는다.** 관개·중간낙수·간단관개 일정과 같은 날짜로 묶는다.
    - (a) PFAS–벼 논문 가운데 노출 농도를 시즌 중 여러 번 잰 것은 없다. Yamazaki†는 관개수 1점, Kim 2019는 수확기 공극수
      1점(지름 200 mm × 길이 300 mm PVC 원통을 박고 2일 뒤 고인 물)이다.
    - (b) 모델의 노출 `C_w^o(t)`는 기본이 상수이고, 시간 형태를 쓸 때는 HYDRUS-1D 계산값을 쓴다(`cwo_profile`). 관측된
      시계열이 있으면 이 계산을 **검증**할 수 있다(지금은 수확 후 토양 1점으로만 본다).
30. **깊이별로 토양을 뜬다**(최소 작토층 / 쟁기바닥층 / 그 아래). 침투량(일 단위 하강 수위)도 적는다.
    - (b) 레포의 HYDRUS 설정은 침투 0.54 cm/d를 2 cm 쟁기바닥층의 Ks로 맞춘 것이고(Tournebize 2006의 쓰쿠바 Andosol
      보류곡선), 단쇄의 용탈이 이 설정에 걸려 있다. 깊이별 농도 하나가 "용탈이 과대한가"를 바로 판정한다.
31. **전구물질 재고(TOP assay)를 토양과 물에서 한 번 잰다.**
    - (b) 단쇄가 모델보다 많이 남아 있는 이유의 후보 가운데 하나다(다른 후보: 침투량, 깊이별 분포, 비평형 탈착). 재고가
      있으면 "밖에서 들어온 양"이 Kd 문제와 분리된다.

---

## 4. 이전 감사·레포 서술과의 차이 (이번에 원문을 읽고 확인한 것)

> **조치(2026-10-25)**: 1–6번은 레포에서 바로잡았습니다 — 감사 표·`Sampling_Protocols.csv`·`raw_si` 머리말·`model_api` 주석의
> 서술을 원문 기준으로 고치고 추론은 추론으로 표시했습니다. 4번(고사엽 하한)은 FACE 비교 스크립트가 두 해석(하한 / 전부
> 부착)의 판정을 모두 출력하도록 바꿨고(품종 생육 보정 시 이식 ORYZA2000은 하한 해석에서 우세, 전부 부착 해석에서 구별 불가),
> 5번(Yang 밀도)은 Wuxi 비교를 19.05 hills m⁻²로도 돌려 판정이 그대로임을 확인했습니다.

1. **Tang 반복 수.** 감사 표 §2.3은 "3반복 × 20주"라고 적었다. 원문은 버킷당 묘 20본과 처리당 3버킷만 보고하고, **매월 채취 때 몇 본을 뽑았는지는 보고하지 않는다.** 20본은 심은 수이지 분석한 시료의 수가 아닐 수 있다.
2. **Tang endosperm = 백미라는 추정.** 감사는 "SI가 백미 수분 기준을 인용하므로 백미일 가능성"이라고 적었다. 그 인용(SI Text S3, GB/T 1354-2018 수분 15.5%)은 **섭취 안전 기준 계산**에 들어간 값이고 분석 시료를 설명하는 문장이 아니다. 감사도 이를 추정으로 표시했지만, 근거가 약하다는 점을 덧붙인다. 원문 기준으로는 "보고 안 함"이다.
3. **Kim 뿌리 건물중을 "하한"으로 보는 해석.** 감사 §1.4와 `raw_si/rice_organ_biomass_literature.csv` 머리말은 "일부 포기만 세척 → 하한"이라고 쓴다. 그러나 Kim 2003은 씻지 않은 포기의 뿌리량을 씻은 포기의 지상부:뿌리 건물중 비로 **추정했다**고 명시한다(p.829). 따라서 일부만 씻었다는 사실이 하한의 근거가 되지는 않는다. 블록 깊이(15 cm) 아래의 뿌리가 빠졌을 가능성은 있지만, 원문은 그것을 말하지 않는다.
4. **Kim 2003 고사엽을 "하한"으로 보는 해석.** CLAUDE.md §6은 Kim의 고사엽 비율을 "detached blades are lost"이므로 하한이라고 쓴다. Kim 2003은 탈락 잎몸을 모았는지 잃었는지 **보고하지 않는다.** 레포의 추론이지 원문의 진술이 아니다.
5. **Yang 2006 재식밀도.** `raw_si/yang2006_wuxi_face_dm.csv` 머리말의 "17.5 x 30 cm = 24 hills m-2"는 원문을 옮긴 것이지만, 원문 자체가 계산과 맞지 않는다(19.05). Hasegawa 2017 SI도 24로 적었다.
6. **Gao 2021 전사 머리말**(`raw_si/gao2021_fig3_digitised.csv`, `gao2021_qingan_phenology.csv`). 원문은 DWST를 "dry biomass of stems"로 쓰고 "green stems"라고 하지 않는다. Table A1의 생육 DOY에는 연도가 적혀 있지 않다(성숙 DOY 261이 2018년 수확일 9월 18일과 맞으므로 "2018년"은 타당한 추론이지만 원문 진술은 아니다).
7. **(2026-10-25, 원문 추가 확인) Kim 뿌리 블록 깊이.** 같은 Shizukuishi 실험에 대해 Kim 2001(1998–1999)은 20 cm, Kim 2003(1998–2000)은 15 cm라고 적었다. 원문끼리 다르다. 레포의 `raw_si` 머리말은 둘을 모두 적어 두었다.
8. **(같은 날) Kim 2001 Table 1의 연도.** 레포는 "1999년(추론)"으로 적었다. 표에는 연도가 없지만, LN·HN을 1999년에만 채취했다는 방법 서술(p.224)이 있으므로 1999년 값이라는 것은 원문에서 바로 따라 나온다. 표 제목의 HN 12 g N m⁻²는 1998년 시비량으로, 원문 내부 불일치다.
9. **(같은 날) Wuxi 생육단계 날짜.** `validation/oryza2000_wuxi_partitioning.py` 주석은 "Hasegawa 2017의 모델러들은 받았지만 공개되지 않았다"고 썼다. Hasegawa 본문은 개화·성숙 날짜를 **SPAR 챔버 시험**의 모델러에게 줬다고만 쓰고, FACE 시험에 대해서는 보정 자료를 줬다고만 쓴다. SI는 단계별 기상 평균을 실으므로 날짜가 존재했던 것은 맞지만, 모델러가 받았다는 진술은 원문에 없다. 주석을 고쳤다.
10. **(같은 날) Liu 2023의 생체중 근거.** `data_obs/neutral_obs_liu2023.csv`의 BASIS 주석은 "All fresh weight samples were recorded"를 근거로 들었는데, 이 문장은 반감기 시험(§2.3.1) 단락에 있다. 레포가 쓰는 세포 하 분획 시험에서는 조직을 분리 후 칭량했고, 재구성에 쓰는 Table S3 질량비는 **동결건조한 분획의 건물 비율**이다. Table S4 농도의 기준은 본문에 없다. 친수성 화합물(log Kow < 1)의 재구성 RCF가 0.44–1.23으로 뿌리 수분 함량 수준인 것은 생체중 기준의 특징이므로 값과 fw 표시는 그대로 두고, 근거 서술을 고치고 SI 확인 항목으로 남겼다.
11. **(같은 날) Kim 2019 SI 표 번호.** 본문은 검출한계를 Table S4, 농도를 Table S5로 인용한다. 레포는 SI 파일 자체의 번호(S5 검출한계, S6 농도)를 쓴다. 같은 표이고 번호 체계만 하나씩 다르다.
12. 그 밖에 Tang과 Li에 관한 감사 기록(탈이온수·증류수 세척, 피막 제거 없음, 동결건조, 건중 기준, Li의 "잎(줄기 포함)"과 표 사이의 불일치, Li 낟알 정의 미보고, Tang 담수 2–3 cm·탈이온수 관개·무시비·150일·매월 채취)은 원문과 **일치한다.**

---

## 5. 확인하지 못한 자료 / 원문에 없는 항목

### 5.1 확인하지 못한 자료

- **2026-10-25에 받아 읽은 것**: Kim et al. 2001, Okada et al. 2001, Hasegawa et al. 2017 본문, Bouman & van Laar 2006, Yamazaki 2023 본문, Kim 2019 본문, Liu 2023 본문(§1.9–1.12).
- **Kropff et al. 1994a**(ORYZA1 책)는 2026-10-25에 공개 저장소에서 받아 읽었다(§1.5). 반복·포기 수·트레이 육묘는 있지만, **건조 온도와 뿌리 처리는 이 책에도 없다**. 이 책이 시험 자료의 출처로 드는 Kropff, Cassman, Penning de Vries & van Laar 1993, *J. Agr. Met.* 48:795–798과, 같은 시험을 다시 기술한 Matthews, Kropff, Bachelet & van Laar (eds) 1995, *Modeling the Impact of Climate Change on Rice Production in Asia*(CAB International/IRRI) 3장도 사용자가 제공해 읽었다(§1.5). **두 문헌에도 건조 온도와 뿌리 처리가 없으므로, 이 시험에서 두 항목은 출처가 없다.**
- **Liu et al. 2002**(Wuxi FACE 시스템, 중국어), **Han et al. 2009**(Gao의 LAI 식 출처, 중국어). 구하지 못했다.
- **Yamazaki 2023 SI.** 뿌리 세척, 70 °C 건조 후 분리, 제현·도정, 이앙·수확일이 SI에만 있다(†).
- **Liu 2023 SI.** Table S3(분획 질량비)와 Table S4(분획 농도)의 단위·기준을 확인해야 재구성 RCF의 기준(생체/건물)이 원문으로 확정된다.
- **입수 요청용 서지** (DOI는 OpenAlex에서 확인, DOI가 없는 것은 인용한 논문의 참고문헌 목록에서 옮김):
  Kim et al. 2001 `10.1046/j.1469-8137.2001.00111.x` · Okada et al. 2001 `10.1046/j.1469-8137.2001.00097.x` ·
  Hasegawa et al. 2017 `10.1038/s41598-017-13582-y` · Bouman & van Laar 2006 `10.1016/j.agsy.2004.09.011` ·
  Yamazaki et al. 2023 `10.1021/acs.est.2c08767` · Kim et al. 2019 `10.1016/j.scitotenv.2019.03.240` ·
  Liu et al. 2023 `10.1016/j.scitotenv.2022.159826`. DOI 없음: Kropff, van Laar & Matthews (eds) 1994a, *ORYZA1: an
  ecophysiological model for irrigated rice production*, SARP Research Proceedings, IRRI/AB-DLO (ORYZA2000 매뉴얼
  참고문헌; 확보함, https://edepot.wur.nl/297737) · Liu et al. 2002, *Chin. J. Appl. Ecol.* 13:1253–1258 (Yang 2006 참고문헌) · Han, Peng & Wei 2009,
  *Water Sav. Irrig.* 12:5–7 (Gao 2021 참고문헌).
- **Tang·Li SI의 쪽 번호.** Word 파일이라 고정 쪽이 없다(LibreOffice로 변환하면 Tang SI가 19쪽이 되지만, 원문 표지는 "12 pages"라고 쓴다). 그래서 Text/Table 번호로 인용했다.

### 5.2 읽은 논문 어디에도 없는 항목

| 항목 | 상태 |
|---|---|
| 기관별 생중량, 기관 수분 함량(θ_fw)의 계절 변화 | 모든 논문 보고 안 함. Tang은 생중량을 쟀으나 값 미공개 |
| 채취 시각 | 모든 논문 보고 안 함 |
| 저울 정밀도 | 모든 논문 보고 안 함 |
| 뿌리 세척에 쓴 체 눈금 | 모든 논문 보고 안 함 |
| 철·망간 피막 제거 | 모든 논문 보고 안 함(이전 감사의 데이터셋도 전부 미제거) |
| 탈락 잎몸 처리 | 모든 논문 보고 안 함(고사 잎을 따로 단 Kim 2001·2003, Yang, Gao, Bouman & van Laar 2006도 떨어진 잎몸을 모았는지는 쓰지 않음) |
| 이삭축 분리 | 모든 논문 보고 안 함 |
| 탈곡 방법, 임실/불임 분리 방법 | 모든 논문 보고 안 함(Kim 2001·2003은 임실 영화를 셌다고만 씀) |
| 제현·도정 조건, 현미/백미 질량 | 생장 논문 전부, Tang, Li 보고 안 함(Yamazaki는 백미:현미 비†, Kim 2019는 도정기로 왕겨만 벗긴 현미, 조건 미기재) |
| 천립중 | Kim 2001 Table 2만 값이 있음(낟알 1개 23.6–25.9 mg). Bouman & van Laar 2006은 쟀다고만 씀. 측정법은 모두 보고 안 함 |
| 회당 포기 수 | Gao, Tang(월별), Li(부분시료당) 보고 안 함 |
| 생육단계 사건 날짜 | Kim 2001, Kim 2003, Yang 2006, Tang, Li 보고 안 함(Hasegawa 2017도 FACE 날짜는 싣지 않음) |
| 육묘 방식 | Yang 2006, Gao 2021 보고 안 함 |
| 엽면적 측정 기기 | Kim 2003, Sasaki 2005, Yang 2006 보고 안 함 |

### 5.3 모델이 요구하는데 어느 문헌에도 없는 값 (2026-12-02, 개정 4 기준)

§5.2는 **이 문서에서 읽은 논문**에 없는 항목이고, 아래는 **레포 전체가 찾아본 끝에** 벼에서 측정값을 찾지 못해
물리적 경계나 다른 작물·다른 조건의 값으로 돌리고 있는 입력이다. 전체 목록과 출처 상태는 `params/value_provenance.csv`와
`docs/ASSUMPTIONS.md`에 있다. "메우는 항목"은 §3의 번호다.

| 모델 입력 | 지금 쓰는 값 | 상태 | 메우는 항목 |
|---|---|---|---|
| 이삭축(rachis) 질량 | 0.5 × WSO(DVS 0.95) | **출처 없음.** 물리적 범위 0–1을 그대로 돌린다 | 9 |
| 뿌리 리그닌 비율 | 0–1 중앙값 | 벼 뿌리 리그닌 자료 없음(물리적 경계) | 28 |
| 잎몸 세포벽 비율 f_cw | 0.0–0.90 중앙값 | **벼 잎몸 자료를 못 읽었다**(물리적 경계) | 28 |
| 뿌리 세포벽 비율 f_cw | 0.11–0.94 중앙값 | 하한만 측정(비섬유성 다당). 상한은 물리적 경계 | 28 |
| 세포벽 흡착 K_cw, 단쇄(PFBA–PFHpA) | 측정된 하한만 | pH ≥ 5.8의 식물 유래 기질 값이 없어 **상한이 없다** | 16 |
| 피막 흡착 K_surf | 0 (꺼 둠) | 피막을 제거한 데이터셋이 없어 식별 불가 | 16 |
| θ_fw의 계절 경로 | 앵커 2점 + DVS 선형 | 선형은 가정. **줄기 전용 값 없음**(지상부 전체로 대체) | 11 |
| 벼 이삭의 단계별 증산 몫 | 출수기·성숙기 2점 + 선형 | 벼에서 단계별로 잰 자료 없음 | 26 |
| 사부 수액량 T_C,Ph | 5.88 L/kg | 왜성 수경 품종 1종, 한 단계(Hayashi & Chino 1990) | 27 |
| φ (사부 환류 ÷ 증산) | 0.057 | **보리** 자료(Jiang 2003 ~ Windt 2006) | 27 |
| 등숙 중 왕겨·현미·이삭축 PFAS | 없음 | 수확기 1점만 존재. 적재 경로·시기가 열려 있다 | 9-1 |
| 단쇄 5물질의 시즌 노출 | HYDRUS 계산값 | 현장 토양이 허용하는 Kd로 수확 후 토양이 안 맞는다 | 29–31 |
| 일본 품종(Koshihikari·Kasalath) 작물 모수 | IR72 + 다른 자포니카 세트를 범위 끝으로 | 품종 보정 세트가 **어디에도 없다** | 1, 5 |
