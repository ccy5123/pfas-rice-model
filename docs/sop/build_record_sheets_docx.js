// =============================================================================
// docs/sop/build_record_sheets_docx.js
// -----------------------------------------------------------------------------
// Builds docs/sop/PFAS_rice_sampling_record_sheets_KR.docx -- the printable field record sheets
// that go with PFAS_rice_sampling_SOP_KR.docx. A4 landscape, one sheet per page, every column
// carrying a light-grey example so the expected format is visible without filling the form in.
//
//   node docs/sop/build_record_sheets_docx.js
// =============================================================================
const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, AlignmentType, Table, TableRow, TableCell,
  WidthType, ShadingType, BorderStyle, PageBreak, PageOrientation, Footer, PageNumber,
} = require("docx");

const OUT = path.join(__dirname, "PFAS_rice_sampling_record_sheets_KR.docx");

const KO = "맑은 고딕";
const INK = "000000";
const GREY = "808080";
const EG = "A6A6A6";          // the light grey of the example text
const HEAD = "E8EEF4";
const SUB = "F4F6F8";

const MARGIN = 850;                       // 1.5 cm
const W = 16838 - 2 * MARGIN;             // A4 landscape content width (DXA)

// --- helpers ---------------------------------------------------------------
const t = (text, o = {}) => new TextRun({
  text, font: KO, size: o.size || 17, bold: o.bold, italics: o.italics, color: o.color || INK,
});
const eg = (text, o = {}) => t(text, { ...o, color: EG, size: o.size || 16 });

function para(children, o = {}) {
  return new Paragraph({
    children: Array.isArray(children) ? children : [t(String(children), o)],
    spacing: { before: o.before ?? 30, after: o.after ?? 30, line: o.line ?? 240 },
    alignment: o.align,
  });
}

function cell(content, { w, shade, bold, align, rowSpan, columnSpan, size } = {}) {
  let kids;
  if (Array.isArray(content) && content[0] instanceof Paragraph) kids = content;
  else if (Array.isArray(content)) kids = [para(content, { align })];
  else kids = [para(String(content), { bold, align, size })];
  return new TableCell({
    children: kids,
    width: { size: w, type: WidthType.DXA },
    shading: shade ? { type: ShadingType.CLEAR, fill: shade, color: "auto" } : undefined,
    margins: { top: 50, bottom: 50, left: 80, right: 80 },
    rowSpan, columnSpan,
  });
}

const BORDERS = {
  top: { style: BorderStyle.SINGLE, size: 6, color: "8C8C8C" },
  bottom: { style: BorderStyle.SINGLE, size: 6, color: "8C8C8C" },
  left: { style: BorderStyle.SINGLE, size: 6, color: "8C8C8C" },
  right: { style: BorderStyle.SINGLE, size: 6, color: "8C8C8C" },
  insideHorizontal: { style: BorderStyle.SINGLE, size: 3, color: "AFAFAF" },
  insideVertical: { style: BorderStyle.SINGLE, size: 3, color: "AFAFAF" },
};

/** rows: array of arrays; each entry is a string, a TextRun[], or {c, opts} */
function grid(widths, rows, { headRows = 1 } = {}) {
  return new Table({
    columnWidths: widths,
    width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
    borders: BORDERS,
    rows: rows.map((r, i) => {
      let col = 0;
      return new TableRow({
        tableHeader: i < headRows,
        children: r.map((c) => {
          const spec = (c && c.c !== undefined) ? c : { c };
          const span = spec.columnSpan || 1;
          let cw = 0;
          for (let k = 0; k < span; k++) cw += widths[col + k] || 0;
          col += span;
          return cell(spec.c, {
            w: cw, shade: spec.shade || (i < headRows ? HEAD : undefined),
            bold: spec.bold ?? i < headRows, align: spec.align || (i < headRows ? AlignmentType.CENTER : undefined),
            columnSpan: span > 1 ? span : undefined, rowSpan: spec.rowSpan, size: spec.size,
          });
        }),
      });
    }),
  });
}

/** blank data rows: n rows of empty cells */
function blanks(widths, n, firstRow) {
  const out = [];
  if (firstRow) out.push(firstRow);
  for (let i = 0; i < n; i++) out.push(widths.map(() => ""));
  return out;
}

function sheetTitle(code, title, note) {
  const kids = [
    new Paragraph({
      children: [t(code + "  ", { size: 22, bold: true, color: "1F3864" }),
                 t(title, { size: 22, bold: true })],
      spacing: { before: 0, after: 60 },
    }),
  ];
  if (note) kids.push(new Paragraph({
    children: [t(note, { size: 16, color: GREY })], spacing: { after: 140 },
  }));
  return kids;
}

/** the common header strip at the top of every sheet */
function headerStrip(extra = []) {
  const base = [
    ["현장", eg("예: 쓰쿠바 A필지")],
    ["품종", eg("예: 고시히카리")],
    ["기록자", eg("예: 홍길동")],
    ["기록일", eg("예: 2027-08-11")],
  ].concat(extra);
  const labelW = 1100, valueW = Math.floor(W / base.length) - labelW;
  const widths = [];
  base.forEach(() => { widths.push(labelW, valueW); });
  const row = [];
  base.forEach(([k, v]) => {
    row.push({ c: k, shade: SUB, bold: true, align: AlignmentType.CENTER, size: 16 });
    row.push({ c: [v], shade: undefined, bold: false });
  });
  return new Table({
    columnWidths: widths,
    width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
    borders: BORDERS,
    rows: [new TableRow({ children: row.map((spec, i) => cell(spec.c, {
      w: widths[i], shade: spec.shade, bold: spec.bold, align: spec.align, size: spec.size,
    })) })],
  });
}

const gap = (after = 160) => new Paragraph({ children: [], spacing: { after } });
const foot = (text) => new Paragraph({
  children: [t(text, { size: 15, color: GREY })], spacing: { before: 120 },
});
const pageBreak = () => new Paragraph({ children: [new PageBreak()] });

// =============================================================================
const body = [];

// ---------------------------------------------------------------- cover
body.push(new Paragraph({
  children: [t("PFAS–벼 시료 채취 기록지", { size: 36, bold: true })],
  alignment: AlignmentType.CENTER, spacing: { before: 600, after: 100 },
}));
body.push(new Paragraph({
  children: [t("「PFAS–벼 시료 채취·전처리 표준작업지침(SOP)」 부속 양식  ·  R-1 ~ R-8", { size: 20, color: GREY })],
  alignment: AlignmentType.CENTER, spacing: { after: 400 },
}));
body.push(grid([2100, W - 2100], [
  ["양식", "쓰는 때"],
  ["R-1  현장·작기 기본 정보", "작기 시작에 1회"],
  ["R-2  생육단계 사건일", "사건이 일어난 날마다 (이앙 · 유수형성 · 출수 · 개화 · 성숙)"],
  ["R-3  식물 채취 회차 기록", "S1–S5 회차마다, 포기마다 1장"],
  ["R-4  지상부 높이 구간", "S 회차마다 (B1–B4)"],
  ["R-5  이삭 분리", "P1–P4 회차마다"],
  ["R-6  뿌리 3분획", "R1–R2 회차마다"],
  ["R-7  논물 · 공극수 · 토양", "W 채수일마다, G1–G3"],
  ["R-8  시료 대장", "채취한 시료를 모두 한 줄씩"],
]));
body.push(gap());
body.push(new Paragraph({
  children: [t("회색 옅은 글씨는 기입 예시입니다. 그 서식에 맞춰 적어 주세요. ", { size: 18 }),
             eg("예: 이렇게 보입니다", { size: 18 }),
             t("   ·   “측정하지 않음”과 “0”을 구분해 적고, 빈칸으로 두지 않습니다.", { size: 18 })],
  alignment: AlignmentType.CENTER, spacing: { before: 200 },
}));
body.push(pageBreak());

// ---------------------------------------------------------------- R-1
body.push(...sheetTitle("R-1", "현장·작기 기본 정보", "작기 시작에 1회 작성. SOP 5.3, 7.2."));
{
  const wd = [2600, 3200, 2600, W - 2600 - 3200 - 2600];
  body.push(grid(wd, [
    ["항목", "기입", "항목", "기입"],
    ["현장명 · 위치", [eg("예: 쓰쿠바 A필지, 36°01′N 140°06′E")], "토양 분류", [eg("예: 흑색 화산회토(Andosol)")]],
    ["품종", [eg("예: 고시히카리")], "필지 면적", [eg("예: 20 m × 30 m")]],
    ["파종일", [eg("예: 2027-04-13")], "이앙일", [eg("예: 2027-05-11")]],
    ["육묘 방식", [eg("예: 육묘 트레이, 비닐하우스")], "육묘 일수", [eg("예: 출아 후 25일")]],
    ["포기 간격", [eg("예: 17.5 cm")], "줄 간격", [eg("예: 30 cm")]],
    ["포기당 본수", [eg("예: 4본")], "계산한 hills m⁻²", [eg("예: 19.05  ← 간격에서 계산한 값")]],
    ["물관리 일정", [eg("예: 담수 → 7/14–7/18 중간낙수 → 간단관개 → 9/10 낙수")], "관개수원", [eg("예: 용수로 (PFAS 분석 대상)")]],
    ["시비", [eg("예: 기비 N 6 g m⁻², 추비 2회")], "수확일", [eg("예: 2027-09-24")]],
    ["건조 방식 (생장용)", [eg("예: 오븐 80 °C, 항량까지")], "건조 방식 (PFAS용)", [eg("예: 동결건조 −80 °C")]],
    ["저울 정밀도", [eg("예: 현장 0.01 g / 실험실 0.0001 g")], "체 눈금 (뿌리 세척)", [eg("예: 2 mm")]],
    ["채취 시간대", [eg("예: 09:00–11:00 (팀이 정함)")], "탈락 잎몸 수거 방법", [eg("예: 포기당 0.25 m² 수면 그물 (팀이 정함)")]],
    ["표면 탈착 조건", [eg("예: 아세토니트릴 30초 헹굼 (팀이 정함)")], "현장 블랭크", [eg("예: 회차당 1점")]],
  ]));
  body.push(foot("팀이 정한 값(채취 시간대, 탈락 잎몸 수거, 탈착 조건, 블랭크 수)은 원문 근거가 없는 항목입니다. 정한 대로 적어 두면 작기 내내 같은 조건으로 유지할 수 있습니다."));
}
body.push(pageBreak());

// ---------------------------------------------------------------- R-2
body.push(...sheetTitle("R-2", "생육단계 사건일", "사건이 일어난 날 그날 적습니다. 채취일과 같은 칸에 적지 않습니다. SOP 5.1."));
{
  const wd = [3000, 2400, 2400, W - 3000 - 2400 - 2400];
  body.push(grid(wd, [
    ["사건", "날짜", "이앙 후 일수", "판정 기준 · 비고"],
    ["이앙", [eg("예: 2027-05-11")], [eg("0")], [eg("예: 손 이앙")]],
    ["분얼 중기", "", "", [eg("예: 최고 분얼기의 절반")]],
    ["유수형성기 (PI)", "", "", [eg("예: 유수 길이 1–2 mm")]],
    ["출수기 (50 % 출수)", "", "", [eg("예: 50 % 포기에서 이삭이 보임")]],
    ["개화기", "", "", ""],
    ["등숙 10일 / 20일 / 30일", "", "", [eg("예: 출수기로부터 셈")]],
    ["성숙기 (수확)", "", "", ""],
  ]));
  body.push(gap(120));
  body.push(para([t("물관리 사건", { bold: true, size: 18 })]));
  body.push(grid([3000, 2400, W - 3000 - 2400], [
    ["사건", "날짜", "비고"],
    ["중간낙수 시작 / 종료", [eg("예: 7/14 – 7/18")], ""],
    ["간단관개 시작", "", ""],
    ["최종 낙수", "", ""],
    ["관개 (날짜를 모두)", "", [eg("예: 6/2, 6/9, 6/17 …")]],
  ]));
  body.push(foot("ORYZA의 발육속도 보정(DRATES)이 이 날짜들을 입력으로 요구합니다. 품종별 작물 모수는 짚·현미 밴드의 1위 입력입니다."));
}
body.push(pageBreak());

// ---------------------------------------------------------------- R-3
body.push(...sheetTitle("R-3", "식물 채취 회차 기록 (S1–S5)", "회차마다, 포기마다 1장. 생중량은 분리 직후 10분 안에 답니다. SOP 6, 7."));
body.push(headerStrip([["회차", eg("예: S3")], ["반복·포기", eg("예: 2-1")]]));
body.push(gap(100));
{
  const wd = [2500, 1700, 1700, 1700, 1700, W - 2500 - 1700 * 4];
  body.push(grid(wd, [
    ["기관", "생중량 (g)", "건물중 (g)", "θ_fw", "시료 번호", "비고"],
    ["뿌리", [eg("예: 41.2")], [eg("예: 9.8")], [eg("예: 0.762")], [eg("예: S3-2-뿌리")], [eg("예: 블록 30×17.5×20 cm")]],
    ["잎몸 (녹색)", "", "", "", "", ""],
    ["잎몸 (고사, 붙어 있음)", "", "", "", "", ""],
    ["잎몸 (탈락, 수거분)", "", "", "", "", [eg("예: 수거 못 함 → 그렇게 적는다")]],
    ["잎집 + 稈", "", "", "", "", [eg("예: 합산. 따로 달았으면 아래 두 줄")]],
    ["  (잎집만)", "", "", "", "", ""],
    ["  (稈만)", "", "", "", "", ""],
    ["이삭 (전체)", "", "", "", "", [eg("예: 분리는 R-5로")]],
    ["합계", "", "", "", "", ""],
  ]));
  body.push(gap(120));
  const w2 = [2500, 3000, 3000, W - 2500 - 6000];
  body.push(grid(w2, [
    ["항목", "값", "항목", "값"],
    ["채취 시작 / 종료 시각", [eg("예: 09:10 / 10:40")], "녹색 엽면적 (cm²)", [eg("예: 1 820  (방법: LI-3100)")]],
    ["분얼(줄기) 수", [eg("예: 18")], "초장 (cm)", [eg("예: 92")]],
    ["물기 처리", [eg("예: 종이타월로 가볍게 닦음")], "건조 시작 일시", [eg("예: 2027-08-11 14:00")]],
  ]));
  body.push(foot("θ_fw = (생중량 − 건물중) / 생중량. 생중량과 건물중이 같은 시료 번호로 묶여야 그 생육단계의 값이 됩니다. 한쪽만 있으면 모델에 쓸 수 없습니다."));
}
body.push(pageBreak());

// ---------------------------------------------------------------- R-4
body.push(...sheetTitle("R-4", "지상부 높이 구간 (B1–B4)", "지면 기준으로 절단합니다. 실제 절단한 높이를 적습니다. SOP 6.4."));
body.push(headerStrip([["회차", eg("예: S4")], ["반복·포기", eg("예: 1-3")]]));
body.push(gap(100));
{
  const wd = [1500, 2300, 1900, 1900, 2300, W - 1500 - 2300 - 1900 * 2 - 2300];
  body.push(grid(wd, [
    ["구간", "절단 높이 (cm)", "생중량 (g)", "건물중 (g)", "시료 번호", "잎몸 포함 여부 · 비고"],
    ["B1", [eg("예: 0–20")], [eg("예: 12.4")], [eg("예: 3.1")], [eg("예: S4-1-B1")], [eg("예: 포함")]],
    ["B2", [eg("예: 20–40")], "", "", "", ""],
    ["B3", [eg("예: 40–60")], "", "", "", ""],
    ["B4", [eg("예: 60 이상")], "", "", "", ""],
    ["합계", "", "", "", "", ""],
  ]));
  body.push(foot("짚 농도 = Σ(구간 농도 × 구간 건물중) / Σ 구간 건물중. 지금은 구간 무게가 없어 다른 논문의 층별 프로파일을 빌려 쓰고 있습니다. 이 표가 그것을 대체합니다."));
}
body.push(pageBreak());

// ---------------------------------------------------------------- R-5
body.push(...sheetTitle("R-5", "이삭 분리 (P1–P4)", "단계마다 무게를 답니다. 왕겨·이삭축을 버리지 않습니다. SOP 6.5."));
body.push(headerStrip([["회차", eg("예: P2")], ["반복", eg("예: 3")]]));
body.push(gap(100));
{
  const wd = [2900, 1900, 1900, 2100, W - 2900 - 1900 * 2 - 2100];
  body.push(grid(wd, [
    ["부위", "생중량 (g)", "건물중 (g)", "시료 번호", "비고 · PFAS 분석 여부"],
    ["이삭 전체", [eg("예: 24.6")], [eg("예: 8.2")], [eg("예: P2-3-이삭")], ""],
    ["이삭축 (rachis)", "", "", "", [eg("예: 분석함 — 출처가 없는 값이라 필수")]],
    ["정조 (rough rice)", "", "", "", ""],
    ["  임실 (개수)", "", "", "", [eg("예: 112립")]],
    ["  불임 (개수)", "", "", "", [eg("예: 18립")]],
    ["왕겨 (husk)", "", "", "", [eg("예: 분석함")]],
    ["현미 (brown rice)", "", "", "", [eg("예: 분석함")]],
    ["백미", "", "", "", ""],
    ["쌀겨", "", "", "", ""],
  ]));
  body.push(gap(120));
  const w2 = [2900, 3400, 2900, W - 2900 * 2 - 3400];
  body.push(grid(w2, [
    ["항목", "값", "항목", "값"],
    ["제현 기계 · 조건", [eg("예: 실험용 제현기, 2회 통과")], "도정 기계 · 시간", [eg("예: 정미기 30초")]],
    ["도정 시 수분", [eg("예: 14.2 %")], "백미 : 현미 (계산)", [eg("예: 0.89")]],
    ["천립중 (g)", [eg("예: 23.8  (몇 립을 어떤 수분에서 달았는지)")], "채취 시각", [eg("예: 10:20")]],
  ]));
  body.push(foot("현미 = (이삭 − 이삭축) × (1 − 왕겨 비율). 지금 모델은 왕겨 비율 0.2075(0.161–0.254), 백미:현미 0.88(0.86–0.90)을 쓰고, 이삭축은 출처가 전혀 없어 물리적 범위 0–1을 그대로 돌립니다."));
}
body.push(pageBreak());

// ---------------------------------------------------------------- R-6
body.push(...sheetTitle("R-6", "뿌리 3분획 (R1–R2)", "질량과 PFAS 양을 모두 달아 수지를 맞춥니다. SOP 8.2."));
body.push(headerStrip([["회차", eg("예: R2")], ["반복", eg("예: 1")]]));
body.push(gap(100));
{
  const wd = [3100, 2100, 2100, 2300, W - 3100 - 2100 * 2 - 2300];
  body.push(grid(wd, [
    ["분획", "생중량 (g)", "건물중 (g)", "시료 번호", "비고"],
    ["세척한 뿌리 전체  W0", [eg("예: 38.6")], [eg("예: 9.1")], [eg("예: R2-1-전체")], [eg("예: 둘로 나누기 전 값")]],
    ["① 표면 흡착 (탈착액)", "", "", "", [eg("예: 액상 부피 50 mL")]],
    ["② 세포벽 (AIR)", "", "", "", ""],
    ["③ 막 · 세포내", "", "", "", ""],
    ["①+②+③ 합", "", "", "", [eg("예: W0 대비 −3 % (손실)")]],
    ["대조: 미분획 뿌리", "", "", "", [eg("예: 같은 포기의 나머지 절반")]],
  ]));
  body.push(gap(120));
  body.push(para([t("PFAS 수지 (분석 결과를 받은 뒤 채움)", { bold: true, size: 18 })]));
  {
    const w2 = [3100, 2600, 2600, W - 3100 - 2600 * 2];
    body.push(grid(w2, [
      ["분획", "농도 (ng/g dw)", "양 (ng)", "전체 대비 비율"],
      ["① 표면 흡착", [eg("예: 41.3")], [eg("예: 128")], [eg("예: 0.52")]],
      ["② 세포벽 (AIR)", "", "", ""],
      ["③ 막 · 세포내", "", "", ""],
      ["합 (①+②+③)", "", "", ""],
      ["대조: 미분획 뿌리", "", "", [eg("예: 합 ÷ 대조 = 0.97")]],
    ]));
  }
  body.push(gap(120));
  body.push(grid([3100, W - 3100], [
    ["항목", "기입"],
    ["탈착 시약 · 농도 · 시간", [eg("예: 아세토니트릴, 30초, 2회 (팀이 정함)")]],
    ["피막 제거 여부", [eg("예: 절반은 제거 전, 절반은 제거 후 분석")]],
    ["분획 방법", [eg("예: 90 kPa 진공 침투 → 4 000 rpm(세포벽) → 10 000 rpm")]],
  ]));
  body.push(foot("발표된 세포 하 분획 자료의 세포벽 비율은 0.29–0.72인데 모델은 0.003–0.11입니다(5–200배). 수지를 맞춰야 “세포벽 과소평가”와 “분획 혼입”을 구분할 수 있습니다."));
}
body.push(pageBreak());

// ---------------------------------------------------------------- R-7
body.push(...sheetTitle("R-7", "논물 · 공극수 · 토양 (W, G)", "식물만으로는 닫히지 않는 항목입니다. SOP 13."));
body.push(headerStrip());
body.push(gap(100));
{
  const wd = [1900, 2200, 2400, 2000, 2200, W - 1900 - 2200 - 2400 - 2000 - 2200];
  body.push(grid(wd, [
    ["날짜", "시료 종류", "채취 위치 · 깊이", "수위 (cm)", "시료 번호", "비고 (관개·낙수 여부, 여과)"],
    [[eg("예: 2027-07-12")], [eg("예: 논물")], [eg("예: 북서 모서리 표층")], [eg("예: 4.5")], [eg("예: W-0712")], [eg("예: 중간낙수 2일 전, 0.45 μm 여과")]],
    ...blanks(wd, 6),
  ]));
  body.push(gap(120));
  body.push(para([t("토양 (G1–G3)", { bold: true, size: 18 })]));
  {
    const w2 = [1900, 2200, 2600, 2600, W - 1900 - 2200 - 2600 * 2];
    body.push(grid(w2, [
      ["회차", "날짜", "층", "깊이 (cm)", "시료 번호 · 비고"],
      ["G1", [eg("예: 2027-05-08")], [eg("예: 작토층")], [eg("예: 0–15")], [eg("예: G1-작토층, 이앙 전")]],
      ["", "", [eg("예: 쟁기바닥층")], [eg("예: 15–17")], ""],
      ["", "", [eg("예: 그 아래")], [eg("예: 17–30")], ""],
      ["G2", "", "", "", [eg("예: 중간낙수 전")]],
      ["G3", "", "", "", [eg("예: 수확 후")]],
    ]));
  }
  body.push(gap(120));
  body.push(grid([3000, 3400, 3000, W - 3000 * 2 - 3400], [
    ["항목", "값", "항목", "값"],
    ["일 감수심 (평균)", [eg("예: 0.6 cm/일")], "측정 기간", [eg("예: 6/1–7/13")]],
    ["TOP assay 시행", [eg("예: 토양 G1, 관개수 1점")], "시행일", [eg("예: 2027-05-08")]],
  ]));
  body.push(foot("단쇄 5물질(PFBA, PFHxA, PFHpA, PFOA, PFBS)은 현장 토양이 허용하는 어떤 Kd로도 수확 후 토양 농도가 설명되지 않습니다. 이 표가 그 판정을 가능하게 합니다."));
}
body.push(pageBreak());

// ---------------------------------------------------------------- R-8
body.push(...sheetTitle("R-8", "시료 대장", "채취한 시료를 모두 한 줄씩. 분석 의뢰와 보관의 기준이 됩니다."));
body.push(headerStrip());
body.push(gap(100));
{
  const wd = [2300, 1500, 1800, 1700, 1700, 1700, 1700, W - 2300 - 1500 - 1800 - 1700 * 4];
  body.push(grid(wd, [
    ["시료 번호", "회차", "기관 · 종류", "채취일", "건조 방식", "건물중 (g)", "보관", "분석 항목"],
    [[eg("예: S3-2-잎몸녹색")], [eg("S3")], [eg("잎몸(녹색)")], [eg("08-11")], [eg("동결건조")], [eg("4.21")], [eg("−20 °C")], [eg("PFAS 11종")]],
    ...blanks(wd, 16),
  ]));
  body.push(foot("“측정하지 않음”과 “0”을 구분해 적습니다. 빈칸으로 두지 않습니다."));
}

// =============================================================================
const doc = new Document({
  creator: "PFAS-rice model",
  title: "PFAS–벼 시료 채취 기록지",
  description: "PFAS_rice_sampling_SOP_KR.docx 부속 양식 (R-1 ~ R-8)",
  styles: { default: { document: { run: { font: KO, size: 17, color: INK },
                                   paragraph: { spacing: { line: 240 } } } } },
  sections: [{
    properties: {
      page: {
        size: { orientation: PageOrientation.LANDSCAPE },
        margin: { top: MARGIN, right: MARGIN, bottom: MARGIN, left: MARGIN },
      },
    },
    footers: {
      default: new Footer({
        children: [new Paragraph({
          alignment: AlignmentType.CENTER,
          children: [t("PFAS–벼 시료 채취 기록지  ·  ", { size: 15, color: GREY }),
                     new TextRun({ children: [PageNumber.CURRENT], font: KO, size: 15, color: GREY })],
        })],
      }),
    },
    children: body,
  }],
});

Packer.toBuffer(doc).then((buf) => {
  fs.writeFileSync(OUT, buf);
  console.log("wrote", OUT, (buf.length / 1024).toFixed(0) + " KB");
});
