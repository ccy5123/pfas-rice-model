// =============================================================================
// docs/sop/build_sop_docx.js
// -----------------------------------------------------------------------------
// Builds docs/sop/PFAS_rice_sampling_SOP_KR.docx -- the field SOP for a PFAS-rice sampling
// season. Content comes from docs/rice_sample_processing_KR.md (the papers' own handling, §1-§2,
// with pages) and §3 (the checklist and the model input each item closes, amendment 4).
// Figures: docs/figures/sop/*.png, drawn by validation/sop_figures.py.
//
//   node docs/sop/build_sop_docx.js
// =============================================================================
const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, ImageRun,
  Table, TableRow, TableCell, WidthType, ShadingType, BorderStyle, LevelFormat,
  PageBreak, Footer, PageNumber, LineRuleType,
} = require("docx");

const HERE = __dirname;
const FIGDIR = path.join(HERE, "..", "figures", "sop", "doc");  // 200-dpi copies
const OUT = path.join(HERE, "PFAS_rice_sampling_SOP_KR.docx");

const KO = "맑은 고딕";
const INK = "000000";
const GREY = "808080";
const ACCENT = "0072B2";
const MODEL = "D55E00";

// A4 portrait, 2 cm margins -> 17.0 cm of content width; the figures are drawn at 16.5 cm
const MARGIN = 1134;
const CONTENT_DXA = 11906 - 2 * MARGIN;
const FIG_W_PX = Math.round((16.5 / 2.54) * 96);

// --- helpers ---------------------------------------------------------------
function pngSize(file) {
  const b = fs.readFileSync(file);
  return { w: b.readUInt32BE(16), h: b.readUInt32BE(20) };
}

function p(text, opts = {}) {
  const runs = Array.isArray(text) ? text : [new TextRun({ text, font: KO, size: opts.size || 20 })];
  return new Paragraph({
    children: runs,
    spacing: { before: opts.before ?? 0, after: opts.after ?? 100, line: opts.line ?? 276 },
    alignment: opts.align,
    indent: opts.indent,
  });
}

function t(text, o = {}) {
  return new TextRun({
    text, font: KO, size: o.size || 20, bold: o.bold, italics: o.italics,
    color: o.color || INK,
  });
}

function bullet(text, level = 0) {
  const runs = Array.isArray(text) ? text : [t(text)];
  return new Paragraph({
    children: runs, numbering: { reference: "sop-bullet", level },
    spacing: { after: 60, line: 276 },
  });
}

let SI = 0;                      // numbering instance, bumped once per procedure block
const nextSteps = () => { SI += 1; };
function step(text, level = 0) {
  const runs = Array.isArray(text) ? text : [t(text)];
  return new Paragraph({
    children: runs, numbering: { reference: "sop-steps", level, instance: SI },
    spacing: { after: 60, line: 276 },
  });
}

/** small grey "source / why" line under a step block */
function note(label, text) {
  return new Paragraph({
    children: [t(label + "  ", { size: 17, bold: true, color: GREY }), t(text, { size: 17, color: GREY })],
    spacing: { before: 40, after: 160, line: 260 },
    indent: { left: 340 },
  });
}

function h(text, level) {
  return new Paragraph({ text, heading: level });
}

function figure(name, caption) {
  const file = path.join(FIGDIR, name + ".png");
  const { w, h: hh } = pngSize(file);
  const width = FIG_W_PX;
  const height = Math.round((FIG_W_PX * hh) / w);
  return [
    new Paragraph({
      children: [new ImageRun({ type: "png", data: fs.readFileSync(file),
                                transformation: { width, height } })],
      alignment: AlignmentType.CENTER,
      spacing: { before: 160, after: 60, line: 240, lineRule: LineRuleType.AUTO },
    }),
    new Paragraph({
      children: [t(caption, { size: 17, color: GREY })],
      alignment: AlignmentType.CENTER, spacing: { after: 220 },
    }),
  ];
}

function cell(children, { w, shade, bold, size, align, color } = {}) {
  const kids = Array.isArray(children) ? children : [new Paragraph({
    children: [t(String(children), { bold, size: size || 18, color })],
    spacing: { before: 40, after: 40, line: 240 },
    alignment: align,
  })];
  return new TableCell({
    children: kids,
    width: { size: w, type: WidthType.DXA },
    shading: shade ? { type: ShadingType.CLEAR, fill: shade, color: "auto" } : undefined,
    margins: { top: 60, bottom: 60, left: 90, right: 90 },
  });
}

function table(widths, rows, { headShade = "EDEDED" } = {}) {
  return new Table({
    columnWidths: widths,
    width: { size: widths.reduce((a, b) => a + b, 0), type: WidthType.DXA },
    rows: rows.map((r, i) => new TableRow({
      tableHeader: i === 0,
      children: r.map((c, j) => cell(c, {
        w: widths[j], shade: i === 0 ? headShade : undefined, bold: i === 0,
      })),
    })),
    borders: {
      top: { style: BorderStyle.SINGLE, size: 4, color: "BFBFBF" },
      bottom: { style: BorderStyle.SINGLE, size: 4, color: "BFBFBF" },
      left: { style: BorderStyle.SINGLE, size: 4, color: "BFBFBF" },
      right: { style: BorderStyle.SINGLE, size: 4, color: "BFBFBF" },
      insideHorizontal: { style: BorderStyle.SINGLE, size: 4, color: "D9D9D9" },
      insideVertical: { style: BorderStyle.SINGLE, size: 4, color: "D9D9D9" },
    },
  });
}

/** a boxed callout paragraph */
function callout(lines, fill = "F2F7FB") {
  return new Table({
    columnWidths: [CONTENT_DXA],
    width: { size: CONTENT_DXA, type: WidthType.DXA },
    rows: [new TableRow({
      cantSplit: true,
      children: [new TableCell({
        width: { size: CONTENT_DXA, type: WidthType.DXA },
        shading: { type: ShadingType.CLEAR, fill, color: "auto" },
        margins: { top: 120, bottom: 120, left: 160, right: 160 },
        children: lines.map((l, i) => new Paragraph({
          children: Array.isArray(l) ? l : [t(l, { size: 19 })],
          spacing: { after: i === lines.length - 1 ? 0 : 80, line: 270 },
        })),
      })],
    })],
    borders: {
      top: { style: BorderStyle.SINGLE, size: 4, color: "BFD6E8" },
      bottom: { style: BorderStyle.SINGLE, size: 4, color: "BFD6E8" },
      left: { style: BorderStyle.SINGLE, size: 4, color: "BFD6E8" },
      right: { style: BorderStyle.SINGLE, size: 4, color: "BFD6E8" },
      insideHorizontal: { style: BorderStyle.NONE, size: 0, color: "auto" },
      insideVertical: { style: BorderStyle.NONE, size: 0, color: "auto" },
    },
  });
}

const spacer = () => new Paragraph({ children: [], spacing: { after: 120 } });

// =============================================================================
// content
// =============================================================================
const body = [];

// --- title page ---
body.push(new Paragraph({
  children: [t("PFAS–벼 시료 채취·전처리 표준작업지침 (SOP)", { size: 40, bold: true })],
  spacing: { before: 1200, after: 120 }, alignment: AlignmentType.CENTER,
}));
body.push(new Paragraph({
  children: [t("포장 1작기 — 식물·뿌리 분획·PFAS 전처리·노출측 시료", { size: 24, color: GREY })],
  spacing: { after: 600 }, alignment: AlignmentType.CENTER,
}));
body.push(callout([
  [t("이 문서의 성격", { bold: true, size: 20 })],
  "모든 절차의 근거는 발표된 논문의 본문·SI에서 직접 읽은 내용이다. 원문에 없는 항목은 “원문 근거 없음 — 팀이 정해 기록”으로 적었고, 일반 지식으로 채우지 않았다.",
  [t("각 항목 끝의 ", { size: 19 }), t("→ 모델", { size: 19, bold: true, color: MODEL }),
   t(" 표시는 그 기록이 닫는 모델 입력이다. 지금 그 입력이 무엇으로 돌아가고 있는지도 함께 적었다.", { size: 19 })],
  "근거 원문: docs/rice_sample_processing_KR.md (논문 12편, 쪽·인용 포함) · docs/literature_db/Growth_Sampling_Protocols.csv (247행)",
], "F7F7F7"));
body.push(spacer());
body.push(new Paragraph({
  children: [t("작성 " , { size: 18, color: GREY }), t("2026-12-02", { size: 18, color: GREY }),
             t("   ·   버전 1.0   ·   대상: 포장 채취·전처리 담당", { size: 18, color: GREY })],
  alignment: AlignmentType.CENTER, spacing: { before: 400 },
}));
body.push(new Paragraph({ children: [new PageBreak()] }));

// --- 1. 목적 ---
body.push(h("1. 목적과 적용 범위", HeadingLevel.HEADING_1));
body.push(p("이 지침은 PFAS–벼 구획 모델이 쓰는 입력을 포장에서 직접 만들기 위한 채취·전처리 절차다. 기존 발표 자료에서 비어 있거나 다른 작물·다른 조건의 값으로 대체되어 있는 항목을 메우는 것이 목적이다."));
body.push(bullet("적용 대상: 담수 논 1작기. 식물(뿌리·줄기·잎·이삭), 논물·공극수, 깊이별 토양."));
body.push(bullet("적용하지 않는 것: 수경·포트 시험(절차가 달라진다), 가공·유통 단계 시료."));
body.push(bullet("이 지침을 그대로 따르면 기존 발표 자료와도 비교할 수 있도록, 논문마다 방식이 다른 곳은 선택지와 출처를 나란히 적고 하나를 고르게 했다."));
body.push(spacer());

body.push(h("1.1 이 채취가 닫는 모델 입력 (우선순위)", HeadingLevel.HEADING_2));
body.push(p("순위는 각 입력을 출처 있는 범위의 양 끝으로 옮겼을 때 결과가 움직이는 폭으로 정했다(11물질 × 3기관)."));
body.push(table([620, 3600, 2400, 3018], [
  ["순위", "무엇을 재는가", "SOP 절", "지금 모델이 쓰는 것"],
  ["1", "같은 포기의 기관별 건물중 + LAI + 생육단계 사건일", "5, 6, 9, 11", "IR72 작물 모수. 짚·현미 밴드의 1위 입력"],
  ["2", "기관별 생중량과 건물중을 짝으로 (θ_fw)", "7", "앵커 2점(DVS 0.65, 2.0) + 선형 보간"],
  ["3", "이삭축 / 왕겨 / 현미 / 백미를 단계적으로 칭량", "6.5", "이삭축은 출처가 전혀 없다 (0–1)"],
  ["4", "뿌리 표면·세포벽·막 3분획 + 질량 수지", "8", "세포벽 몫 0.003–0.11 (관측 0.29–0.72)"],
  ["5", "기관 조성(단백·인지질·세포벽·리그닌)", "12", "잎 f_cw는 물리적 경계 0–0.90"],
  ["6", "논물·공극수 시계열, 깊이별 토양, 전구물질", "13", "단쇄 5물질의 시즌 노출이 열려 있다"],
]));
body.push(spacer());

// --- 2. 용어 ---
body.push(h("2. 용어와 시료 번호 체계", HeadingLevel.HEADING_1));
body.push(p("회차 기호는 기록지의 시료 번호에 그대로 쓴다. 번호 하나가 어느 회차·어느 반복·어느 기관인지 번호만 보고 알 수 있어야 한다."));
body.push(table([1500, 2300, 5838], [
  ["기호", "뜻", "회차"],
  ["S1–S5", "식물 전 기관 채취", "분얼 중기 · 유수형성기 · 출수기 · 등숙 20일 · 성숙기"],
  ["P1–P4", "이삭 기관 분리", "등숙 10일 · 20일 · 30일 · 성숙기"],
  ["R1–R2", "뿌리 3분획", "유수형성기 · 성숙기"],
  ["W", "논물·공극수", "7–10일 간격 + 관개·낙수 전후"],
  ["G1–G3", "깊이별 토양", "이앙 전 · 중간낙수 전 · 수확 후"],
  ["B1–B4", "지상부 높이 구간", "0–20 / 20–40 / 40–60 / 60 cm 이상"],
]));
body.push(spacer());
body.push(p([t("시료 번호 형식: ", { bold: true }),
             t("회차-반복-기관-(구간)", { bold: true, color: ACCENT }),
             t("   예) S3-2-잎몸녹색, P2-1-왕겨, R1-3-세포벽, W-0714, G2-작토층", { color: GREY })]));
body.push(p([t("기관 이름은 아래 정의로 통일한다. 논문마다 다른 부위를 같은 이름으로 불러서 생긴 혼란이 지금 모델의 가장 큰 불확실성 가운데 하나다.", { size: 19, color: GREY })]));
body.push(table([2000, 4000, 3638], [
  ["이름", "정의", "주의"],
  ["잎몸", "엽신만. 녹색 / 고사 / 탈락을 따로 센다", "잎집을 넣지 않는다"],
  ["줄기", "잎집 + 稈 (여력이 되면 따로 달고 합산도 남긴다)", "Sasaki 2005의 정의와 같다"],
  ["짚", "줄기 + 잎몸 (고사·탈락 포함)", "모델의 '짚'이 이 정의다"],
  ["이삭", "이삭축 + 정조 전체 (ORYZA의 WSO)", "왕겨를 포함한다"],
  ["정조", "왕겨가 붙은 낟알 (rough rice)", "임실·불임을 센다"],
  ["현미", "왕겨를 벗긴 낟알 (brown rice)", "모델이 점수를 매기는 '낟알'"],
  ["백미", "현미를 도정한 것 + 쌀겨를 따로", "백미:현미 비를 남긴다"],
]));
body.push(spacer());

// --- 3. 준비물 ---
body.push(h("3. 준비물과 오염 관리", HeadingLevel.HEADING_1));
body.push(h("3.1 재질", HeadingLevel.HEADING_2));
body.push(bullet([t("PFAS 시료에 닿는 모든 것은 폴리프로필렌(PP) 또는 폴리에틸렌(PE)로 한다. ", {}), t("PTFE·테플론 코팅 기구와 용기는 쓰지 않는다.", { bold: true })]));
body.push(bullet("모든 용기는 사용 전 Milli-Q 물로 미리 씻는다."));
body.push(bullet("운반: PP 봉지에 밀봉하고 아이스백에 넣어 당일 실험실로 옮긴다."));
body.push(note("근거", "Tang 2026 SI Text S2(전 과정 PP, 용기 Milli-Q 사전 세척) · Li 2025 p.2(PP 봉지 + 아이스백 즉시 운반)."));
body.push(h("3.2 목록", HeadingLevel.HEADING_2));
body.push(table([2600, 6938], [
  ["구분", "품목"],
  ["채취", "삽, 흙 블록 틀(정해진 폭×길이×깊이), 전정가위, 줄자(높이 구간 절단용), 표식 말뚝"],
  ["용기", "PP 지퍼백(기관별), PP 광구병(물 시료), 아이스박스, 아이스팩"],
  ["세척", "흐르는 물 설비, 체(눈금을 정해 기록), Milli-Q 또는 증류수, 종이타월"],
  ["칭량", "현장 저울(0.01 g 이하) + 실험실 저울(0.001 g 이하), 칭량 접시"],
  ["건조", "동결건조기(PFAS용) 또는 강제송풍 오븐(생장용), 데시케이터"],
  ["물·토양", "PVC 원통(지름 200 mm × 길이 300 mm, 뚜껑), GF/F 여과기(0.45 μm), 토양 코어러, 감수심 측정 말뚝"],
  ["기록", "이 SOP의 기록지(인쇄), 유성펜, 방수 클립보드, 카메라"],
]));
body.push(note("근거", "공극수 원통 규격과 2일 체류, 500 mL를 0.45 μm로 여과: Kim 2019 p.715."));
body.push(h("3.3 현장 블랭크", HeadingLevel.HEADING_2));
body.push(bullet("회차마다 현장 블랭크 1점(Milli-Q를 현장에서 용기에 옮겨 담아 같이 운반)을 둔다."));
body.push(note("원문 근거 없음", "읽은 PFAS–벼 논문은 현장 블랭크 수를 보고하지 않는다. 회차당 1점은 팀이 정한 값이다. 정한 대로 기록지에 남긴다."));

// --- 4. 안전 / 원칙 ---
body.push(h("4. 지켜야 할 원칙 네 가지", HeadingLevel.HEADING_1));
body.push(callout([
  [t("① 생중량과 건물중은 반드시 짝으로.", { bold: true, size: 20 })],
  "한쪽만 있으면 모델에 쓸 수 없다. 기존 논문 전부가 건물중만 보고해서 생긴 공백이 바로 이것이다.",
  [t("② 날짜는 생육단계 이름과 따로 적는다.", { bold: true, size: 20 })],
  "“출수기에 채취”가 아니라 “8월 11일 채취, 50 % 출수는 8월 9일”이라고 적는다.",
  [t("③ 버리는 부위가 없다.", { bold: true, size: 20 })],
  "왕겨·이삭축·고사엽·탈락 잎몸은 모두 모델의 구획이다. 특히 왕겨를 버리면 낟알 경로를 시험할 수 없다.",
  [t("④ 원문 근거가 없는 선택은 “팀이 정했다”고 적는다.", { bold: true, size: 20 })],
  "탈착 시약, 탈락 잎몸 수거 방법, 채취 시각 같은 항목이 그렇다. 정한 값을 적어 두면 나중에 다시 쓸 수 있다.",
]));
body.push(spacer());

// --- 5. 채취 설계 ---
body.push(h("5. 채취 설계", HeadingLevel.HEADING_1));
body.push(...figure("sop_timeline", "그림 1. 회차별 채취 시기. 기호는 기록지의 시료 번호에 그대로 쓴다."));

body.push(h("5.1 생육단계 사건일을 채취일과 따로 기록한다", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("이앙일, 유수형성기, 출수기(50 % 출수), 개화기, 성숙기의 실제 날짜를 사건이 일어난 날 기록한다."));
body.push(step("채취일은 별도 칸에 적는다. 채취일에 단계 이름만 붙이지 않는다."));
body.push(note("근거", "사건 날짜를 보고한 것은 Sasaki 2005(PI 약 54 DAT, 출수 78 DAT)와 Gao 2021(Table 2)뿐이다. Kim 2003, Yang 2006, Tang, Li는 채취일에 단계 이름만 붙였다."));
body.push(note("→ 모델", "지금 기본 시나리오는 출수일과 수확일만 품종별로 보정해 쓴다. 그 사이의 네 날짜가 있어야 품종별 발육속도(DVRJ·DVRI·DVRP·DVRR)를 보정할 수 있다 — 짚·현미 밴드의 1위 입력."));

body.push(h("5.2 포기 선정 기준을 정하고 기록한다", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("소구 여러 곳에서 100포기의 줄기 수를 세고, 평균 줄기 수를 가진 포기를 고른다(Yang 2006 방식)."));
body.push(step("보호구 포기는 채취하지 않는다. 채취한 자리는 보호구 예비 포기로 보식하고, 그 포기는 이후 채취하지 않는다."));
body.push(step("회차마다 독립 3반복 이상(소구 안의 다른 위치)."));
body.push(note("근거", "Yang 2006 p.14(100포기 계수 후 평균 5포기) · Kim 2003 p.829(구당 1–3곳에서 4–6포기, 이웃 포기 교란 최소화, 보호구 보식)."));
body.push(note("→ 모델", "회당 포기 수를 보고하지 않은 자료(Gao, Tang, Li)는 분산을 해석할 수 없다."));

body.push(h("5.3 재식 제원을 모두 적는다", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("포기 간격, 줄 간격, 포기당 본수, 그리고 계산한 hills m⁻²를 네 칸 모두 채운다."));
body.push(note("근거", "Yang 2006은 17.5 × 30 cm를 24 hills m⁻²로 적었는데 계산하면 19.05다. 둘 다 적어야 이런 불일치를 잡을 수 있다."));
body.push(note("→ 모델", "포기당 무게를 m² 단위로 바꾸는 데 쓴다. 드라이버는 kg/hill, ORYZA는 kg ha⁻¹."));

body.push(h("5.4 채취 시각을 적는다", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("채취를 시작한 시각과 끝낸 시각을 적는다. 시간대는 회차마다 같게 맞춘다."));
body.push(note("원문 근거 없음", "읽은 논문 가운데 채취 시각을 보고한 것은 하나도 없다. 어느 시간대로 할지는 팀이 정한다. 생중량을 θ_fw에 쓰므로 회차 사이에 같은 조건이어야 한다."));

body.push(h("5.5 같은 날, 같은 포기에서 전부 잰다", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("기관 무게와 엽면적(LAI)을 같은 날 같은 포기에서 잰다."));
body.push(note("근거", "ORYZA2000 매뉴얼 p.164: 분배계수를 추정하려면 무게 관측을 모두 같은 날에 해야 하고, LAI도 가능하면 같은 날 잰다."));

// --- 6. 식물 채취와 기관 분리 ---
body.push(h("6. 식물 채취와 기관 분리", HeadingLevel.HEADING_1));
body.push(...figure("sop_plant_flow", "그림 2. 한 포기의 처리 흐름. ④와 ⑤를 같은 시료 번호로 묶는 것이 핵심이다."));

body.push(h("6.1 포기 굴취와 뿌리 채취 부피", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("포기마다 정해진 흙 블록을 파낸다. 폭 × 길이 × 깊이를 정해 두고, 실제로 판 값을 기록한다."));
body.push(step("블록 크기는 줄·포기 간격과 맞추는 것이 기존 방식이다."));
body.push(note("근거", "Kim 2003 p.829는 폭 30 × 길이 17.5 × 깊이 15 cm, 같은 실험을 쓴 Kim 2001 p.224–225는 깊이 20 cm라고 적었다(원문끼리 다르다). 다른 논문은 채취 부피를 보고하지 않았고 Yang 2006은 뿌리를 다루지 않았다."));
body.push(note("→ 모델", "레포의 논 뿌리 질량 기준값이 이 자료에서 나왔다. 블록보다 깊은 뿌리가 빠지는지를 원문이 말하지 않아 레포가 “하한”으로 추론하고 있다. 깊이를 남기면 그 추론이 필요 없어진다."));

body.push(h("6.2 잎몸: 녹색 / 고사 / 탈락을 따로 센다", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("녹색 잎몸과 고사 잎몸을 따로 칭량한다."));
body.push(step("떨어진 잎몸을 가능한 범위에서 수거해 “탈락 잎몸”으로 따로 칭량한다. 수거 방법과 면적을 적는다."));
body.push(note("근거", "녹색/고사를 나눈 것은 Kim 2001·2003, Yang 2006, Gao 2021, IR72DS92(WLVG/WLVD). 나누지 않은 것은 Sasaki, Tang, Li. 탈락 잎몸을 어떻게 했는지 보고한 논문은 한 편도 없다."));
body.push(note("원문 근거 없음", "수거 방법(그물, 수면 수거 등)과 면적은 팀이 정해 기록한다."));
body.push(note("→ 모델", "수확 관측 연산자가 고사엽을 ORYZA의 잎 사멸 속도로 복원해 잎과 짚에 넣는다. 기본은 “떨구지 않는다(=1)”이고 “전부 유실(=0)”은 민감도다. 실측값이 이 스위치를 대체한다. 지금 Shizukuishi 비교의 판정이 이 해석에 따라 갈린다."));

body.push(h("6.3 잎집은 줄기에 넣는다", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("잎집을 줄기에 포함하고, 그렇게 했다고 기록한다. 여력이 되면 잎집과 稈을 따로 달고 합산값도 남긴다."));
body.push(note("근거", "Kim 2003, Yang 2006, Sasaki 2005(“Stem includes leaf sheath and culm”)가 그렇게 했고 ORYZA도 줄기와 잎집을 함께 다룬다(매뉴얼 p.37). Gao, Tang, Li, IR72DS92는 잎집을 어디에 넣었는지 보고하지 않았다."));

body.push(h("6.4 지상부 높이 구간", HeadingLevel.HEADING_2));
body.push(...figure("sop_height_bands", "그림 3. 지상부 높이 구간(B1–B4). 구간 무게가 짚 농도의 가중치가 된다."));
nextSteps();
body.push(step("지면을 기준으로 0–20 / 20–40 / 40–60 / 60 cm 이상에서 절단한다. 실제 절단한 높이를 기록한다."));
body.push(step("구간마다 생중량·건물중·PFAS 농도를 따로 낸다. 잎몸을 구간에 포함했는지 여부를 적는다."));
body.push(note("근거", "Yamazaki 2023은 이 네 구간(잎 포함)으로 농도를 냈지만 구간 무게는 내지 않았다."));
body.push(note("→ 모델", "짚 농도 = Σ(구간 농도 × 구간 건물중) / Σ 구간 건물중. 지금은 구간 무게가 없어 다른 논문(Tanaka 2022)의 층별 프로파일 두 개를 범위의 끝으로 빌려 쓴다. 이 표가 그것을 대체한다."));

body.push(h("6.5 이삭을 단계적으로 나눈다", HeadingLevel.HEADING_2));
body.push(...figure("sop_panicle_split", "그림 4. 이삭의 단계적 분리. 단계마다 무게를 달고, 왕겨·현미·이삭축을 각각 분석한다."));
nextSteps();
body.push(step("이삭 전체의 생중량을 먼저 단다."));
body.push(step("이삭축(rachis)을 떼어 따로 칭량한다. — 필수 항목."));
body.push(step("정조에서 임실·불임을 세어 나눈다."));
body.push(step("제현하여 왕겨와 현미로 나누고, 둘 다 칭량 + PFAS 분석한다."));
body.push(step("현미를 도정해 백미와 쌀겨로 나누고 둘 다 칭량한다. 도정 기계·시간·수분을 적는다."));
body.push(step("P1–P4 회차마다 1–5를 반복한다."));
body.push(note("근거", "논문마다 다른 부위를 냈다: Kim 2003은 임실 영화 건물중, Yang 2006은 14 % 수분 수량, Gao 2021은 정의 없는 “dry grain yield”, Yamazaki는 왕겨/쌀겨/백미(백미:현미 86–90 %), Kim 2019는 현미, Tang의 chaff/endosperm과 Li의 grains/paddy rice는 정의가 없다. 이삭축을 따로 단 논문은 없다."));
body.push(note("→ 모델", "현미 = (이삭 − 이삭축) × (1 − 왕겨 비율 h(t)). 왕겨 비율의 성숙기 값은 0.2075(범위 0.161–0.254), 백미:현미는 0.88(0.86–0.90)을 쓰고, 이삭축은 출처가 전혀 없어 물리적 범위 0–1을 그대로 돌린다. 왕겨·이삭축은 물관이 실어 온 PFAS가 머무는 말단 풀이고 현미는 사부로만 채워지므로, 왕겨/현미 농도비가 이 구조의 직접 시험이다."));

// --- 7. 칭량과 건조 ---
body.push(h("7. 칭량과 건조", HeadingLevel.HEADING_1));
body.push(h("7.1 생중량은 분리 직후에 단다", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("기관을 분리한 직후(10분 안) 생중량을 단다. 저울 정밀도를 기록한다."));
body.push(step("세척한 시료는 표면 물기를 어떻게 처리했는지 적는다(닦았는지, 어떻게)."));
body.push(note("근거", "생장 논문 4편과 IR72DS92는 건물중만 냈다. Tang은 분리 직후 생중량을 달았지만(“The plant tissues were immediately weighed”) 기관별 값은 공개하지 않았다. 물기 처리를 보고한 벼 논문은 없다(이전 감사 기준 Briggs 1982는 blot, Hwang 2017은 종이타월)."));
body.push(callout([
  [t("주의 — 전체를 먼저 말리면 안 된다.", { bold: true, size: 20, color: "C00000" })],
  "Yamazaki처럼 식물체 전체를 70 °C에서 1주 말린 뒤에 기관을 나누면 기관별 생중량은 원리적으로 얻을 수 없다. 반드시 생체 상태에서 기관을 나누고 단다.",
], "FDF2F2"));

body.push(h("7.2 건조 방식을 하나로 정한다", HeadingLevel.HEADING_2));
body.push(table([3000, 3300, 3238], [
  ["용도", "방식", "출처"],
  ["PFAS 분석용", "동결건조 (−80 °C)", "Tang 2026 · Li 2025 · Kim 2019(낟알 −30 °C)"],
  ["생장(건물중)용", "오븐 80 °C, 항량까지", "Yang 2006 · Gao 2021"],
  ["생장(대안)", "오븐 80 °C, 1주, 강제송풍", "Kim 2001 · Kim 2003"],
]));
nextSteps();
body.push(step("고른 방식과 항량 확인 여부를 기록지에 적는다. 작기 중간에 바꾸지 않는다."));
body.push(note("→ 모델", "θ_fw = (생중량 − 건물중) / 생중량. 같은 시료 번호로 묶여 있어야 그 생육단계의 값이 된다."));

body.push(h("7.3 지금 모델이 쓰는 θ_fw", HeadingLevel.HEADING_2));
body.push(p("아래가 이 채취로 대체될 값이다. 기관마다 앵커 2점뿐이고 그 사이는 선형이라고 가정하고 있다."));
body.push(table([1800, 2600, 2600, 2538], [
  ["기관", "DVS ≤ 0.65 (영양생장)", "DVS 2.0 (성숙기)", "출처의 성격"],
  ["뿌리", "0.8245 (0.761–0.888)", "0.6365 (0.506–0.767)", "유묘–영양생장기 4편 / 성숙기 포트 6편"],
  ["줄기", "0.816 (0.726–0.906)", "0.7095 (0.645–0.774)", "줄기만 잰 자료 없음 — 지상부 전체로 대체"],
  ["잎", "0.731 (단일값)", "0.659 (단일값)", "분얼기 183계통 / 성숙기 지엽, 각 1점"],
  ["현미", "0.21 (단계 구분 없음)", "", "수확기 값만"],
]));
body.push(note("→ 모델", "성숙기 뿌리 θ는 PFBA–PFHpA의 뿌리 밴드 1위 입력이다. 줄기 전용 값과 계절 경로가 이 표의 공백이다."));

// --- 8. 뿌리 ---
body.push(h("8. 뿌리: 세척과 3분획", HeadingLevel.HEADING_1));
body.push(...figure("sop_root_fraction", "그림 5. 뿌리 세척 뒤 3분획과 질량 수지. 같은 포기의 절반은 미분획 대조로 둔다."));

body.push(h("8.1 세척", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("흐르는 물로 흙과 이물질을 씻는다. 쓴 물의 종류, 체 눈금, 헹굼 횟수를 모두 기록한다."));
body.push(note("근거", "흐르는 물: Kim 2003, Sasaki 2005. 탈이온수: Tang. 증류수: Li. 수돗물 후 Milli-Q: Yamazaki. 탈이온수 3회 + 아세토니트릴: Liu 2023. 체 눈금을 보고한 논문은 없고, 헹굼 횟수를 쓴 것은 Liu뿐이다."));
body.push(note("→ 모델", "세척 강도에 따라 미세근 손실과 표면 흙 잔류가 달라지고, 뿌리 건물중과 PFAS 농도가 같이 움직인다."));

body.push(h("8.2 3분획 (R1, R2 회차에서만)", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("세척한 뿌리의 생중량 W0을 기록하고 둘로 나눈다. 절반은 미분획 대조로 그대로 분석한다."));
body.push(step("① 표면 흡착: 탈착액으로 표면을 벗겨내고, 탈착액을 분석한다. 시약·농도·시간은 팀이 정해 기록한다."));
body.push(step("② 세포벽: 남은 뿌리에서 알코올 불용성 잔사(AIR)를 분리한다."));
body.push(step("③ 막·세포내: 남은 심플라스트 분획."));
body.push(step("세 분획 모두 질량과 PFAS 양을 둘 다 단다."));
body.push(step("수지를 확인한다. 질량: W1 + W2 + W3 = W0 (손실은 기록). 물질: PFAS1 + PFAS2 + PFAS3 = 미분획 뿌리의 PFAS."));
body.push(note("근거", "표면 탈착 단계가 있는 유일한 자료는 Liu 2023(탈이온수 3회 + 아세토니트릴 빠른 헹굼)이고, 분획은 90 kPa 진공 침투로 아포플라스트를 뽑은 뒤 4000 rpm(세포벽)과 10,000 rpm(소기관·가용)으로 나눴다(p.2–3). 철·망간 피막을 제거한 데이터셋은 하나도 없다."));
body.push(note("원문 근거 없음", "탈착 시약과 조건은 이 문헌들에 근거가 없다. 팀이 정해 기록한다."));
body.push(callout([
  [t("왜 수지를 맞춰야 하는가", { bold: true, size: 20 })],
  "지금 모델이 뿌리 PFAS 가운데 세포벽에 두는 몫은 0.003–0.11인데, 발표된 세포 하 분획 자료(Guo, Liu, Yu, Wang의 11물질)는 0.29–0.72다 — 5배에서 200배. 모든 자료, 모든 물질이 같은 쪽이다.",
  "원인 후보가 둘인데 수지 없이는 구분되지 않는다. (가) 세포벽 흡착을 과소평가했다. (나) 분획할 때 표면·막의 PFAS가 세포벽 침전에 섞였다. Liu 2023은 뿌리 PFAS의 81.5–91.2 %가 표면 흡착 분획이라고 보고한다.",
  [t("→ 모델", { bold: true, color: MODEL }), t("  K_cw(PFOA 2.19, PFOS 4.15 L/kg)와 K_PL의 균형. 표면 흡착 항 K_surf는 피막을 제거한 자료가 없어 0으로 꺼 둔 상태다.", {})],
]));

body.push(h("8.3 피막", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("철·망간 피막 제거 단계를 넣되, 같은 뿌리를 둘로 나눠 제거 전과 제거 후를 모두 분석한다."));
body.push(note("이유", "기존 자료는 전부 미제거다. 제거 전 시료가 있어야 기존 자료와 비교할 수 있다."));

body.push(h("8.4 지상부 : 뿌리 비", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("지상부:뿌리 비는 건물중 기준으로 적는다."));
body.push(note("근거", "Kim 2003이 건물중 비를 썼다. 생중량 비를 쓴 자료(Nada 2018)와 섞이지 않게 한다."));

// --- 9. 엽면적 ---
body.push(h("9. 엽면적", HeadingLevel.HEADING_1));
nextSteps();
body.push(step("녹색 잎만 잰다. 측정 방법(기기 또는 계산식)을 기록한다."));
body.push(step("계산식으로 할 경우: LAI = 0.75 × ρ × (1/3) × ΣΣ(길이 × 너비), ρ는 재식밀도."));
body.push(note("근거", "Gao 2021 p.3(식 1, Han et al. 2009 인용). Kim, Yang, Sasaki는 녹색 잎면적을 쟀지만 기기를 밝히지 않았다."));
body.push(note("→ 모델", "생장 드라이버의 LAI·SLA 검증. 분배계수 추정에도 같은 날 값이 필요하다(5.5)."));
body.push(spacer());

// --- 10. PFAS 전처리 ---
body.push(h("10. PFAS 분석용 전처리", HeadingLevel.HEADING_1));
nextSteps();
body.push(step("세척: 세척수 종류와 헹굼 횟수를 기록한다."));
body.push(step("건조·분쇄: 동결건조 후 분말화한다. 분쇄 기기를 기록한다."));
body.push(step("추출: 쓴 양과 용매를 기록한다."));
body.push(step("보관: 분리 즉시 −80 °C 또는 −20 °C. 분말 보관 조건도 적는다."));
body.push(step("농도는 건중 기준으로 보고하되, 같은 시료의 생중량과 건물중을 함께 남긴다."));
body.push(note("근거", "Tang 2026 p.3: 분말 1 g + 메탄올 5 mL 초음파, SI Text S2에 따르면 3회 반복. Li 2025: 1 g + 아세토니트릴 6 mL, 3회. Kim 2019 p.716: 2 g을 Fritsch Mini-mill로 분쇄. Yamazaki: 추출에 건중 5 g. Tang은 토양을 −20 °C에 보관했고, 분말 보관 조건은 Tang·Li 모두 보고하지 않았다."));
body.push(note("→ 모델", "모델 내부 계산은 생중량 기준이고 관측 비교는 건중 기준이다. 환산에 쓰는 θ는 그 시료의 생육단계 값이어야 한다(7.3)."));
body.push(spacer());

// --- 11. 수량 ---
body.push(h("11. 수량", HeadingLevel.HEADING_1));
nextSteps();
body.push(step("수확 면적 또는 포기 수, 원시 무게를 적는다."));
body.push(step("오븐 건조 기준과 14 % 수분 기준을 둘 다 남긴다."));
body.push(step("낟알 질량과 이삭 질량을 둘 다 남긴다(수확지수의 정의가 논문마다 다르다)."));
body.push(step("천립중과 임실률은 선택. 재는 경우 몇 립을 어떤 수분에서 달았는지 적는다."));
body.push(note("근거", "Kim 2001·2003은 임실 낟알 건물중, Yang 2006은 2 m²·14 % 생중량 기준, Gao 2021은 1 m² × 6에 수분 기준 미상. ORYZA의 WRR14 = 낟알 건물중 / 0.86(매뉴얼 p.74). Yang의 HI는 이삭 비율이다(p.18). 천립중 값을 실은 것은 Kim 2001 Table 2(낟알 1개 23.6–25.9 mg)뿐이고, 측정법을 보고한 논문은 없다."));

// --- 12. 증산·사부·조성 ---
body.push(h("12. 증산·사부·조성 (여력이 있으면)", HeadingLevel.HEADING_1));
body.push(p("이 세 가지는 지금 모델이 벼가 아닌 작물이나 한 번의 측정에 기대고 있는 곳이다. 위 채취와 같은 날에 붙이면 된다."));

body.push(h("12.1 기관별 증산 분배", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("잎몸 / 잎집+稈 / 이삭의 증산 몫을 생육단계마다(최소 출수기와 성숙기) 잰다."));
body.push(note("원문 근거 없음", "벼 이삭의 증산 몫을 단계별로 잰 자료를 찾지 못했다. 측정 방법(기관 봉지 + 중량 감소, 수액 흐름, 기관별 가스교환)은 팀이 정해 기록한다."));
body.push(note("→ 모델", "기본 구성에서 각 기관은 자기 증산이 실어 온 PFAS를 그대로 가진다. 지금 값은 잎집+稈 0.29(0.22–0.36), 출수기 이삭 0.21(0.09–0.33), 성숙기 이삭 0.07(0–0.14)이고 그 사이는 선형(가정)이다. 짚 밴드에서 3–5위."));

body.push(h("12.2 사부 수액", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("낟알 건물 1 kg을 채우는 데 들어간 사부 수액량을 등숙기에 잰다."));
body.push(step("가능하면 영양생장기의 수분 수지를 한 번 닫아 φ(잎에서 뿌리로 되돌아가는 사부 수량 ÷ 증산량)를 구한다."));
body.push(note("→ 모델", "T_C,Ph = 5.88 L/kg(4.68–7.08)은 왜성 수경 품종 1종을 한 단계에서 잰 Hayashi & Chino 1990 한 편이다. 현미 밴드에서 11물질 모두 3–4위이고 짚에는 전혀 듣지 않는다. φ = 0.057(0.014–0.10)은 보리 자료이고, 짚 밴드에서 11물질 모두 2–3위다."));

body.push(h("12.3 기관 조성", HeadingLevel.HEADING_2));
nextSteps();
body.push(step("조단백(N × 6.25), 인지질, 세포벽(NDF 또는 알코올 불용성 잔사), 리그닌 비율을 기관별·단계별로 분석한다."));
body.push(note("근거", "질소는 이미 재는 논문이 많다(Kim 2001·2003: 0.5 mm 분쇄 후 micro-Kjeldahl). 추가 비용이 작은 항목이다."));
body.push(note("→ 모델", "결합계수 B = θ + (1−θ)(f_prot·K_prot + f_PL·K_PL + f_cw·K_cw). 지금 물리적 경계를 그대로 범위로 쓰는 칸이 남아 있다: 뿌리 f_cw 0.11–0.94(하한만 측정), 잎 f_cw 0.0–0.90(벼 잎몸 자료를 못 읽었다), 뿌리 리그닌 비율 0–1. 뿌리 f_cw는 PFBS 뿌리 밴드의 1위."));

// --- 13. 노출측 ---
body.push(h("13. 노출측 시료: 물과 토양", HeadingLevel.HEADING_1));
body.push(...figure("sop_exposure", "그림 6. 노출측 시료. 식물만 채취해서는 닫히지 않는 문제가 여기에 있다."));
nextSteps();
body.push(step("논물: 7–10일 간격으로 채수하고, 관개와 낙수 전후에는 반드시 받는다. 관개수 유입도 같이 받는다(유입이 노출원이다)."));
body.push(step("공극수: PVC 원통(지름 200 mm × 길이 300 mm)을 흙에 박고 뚜껑을 덮어 2일 둔 뒤 고인 물을 받는다. 500 mL를 0.45 μm로 여과한다."));
body.push(step("토양: 작토층 / 쟁기바닥층 / 그 아래로 나눠 뜬다. 이앙 전(G1), 중간낙수 전(G2), 수확 후(G3)."));
body.push(step("침투: 논물 수위를 매일 기록해 일 단위 감수심을 낸다."));
body.push(step("전구물질: 토양과 물에서 TOP assay를 1회 한다."));
body.push(note("근거", "공극수 방법은 Kim 2019 p.715. 노출 농도를 시즌 중 여러 번 잰 PFAS–벼 논문은 없다(Yamazaki는 관개수 1점, Kim은 수확기 공극수 1점)."));
body.push(note("→ 모델", "단쇄 5물질(PFBA, PFHxA, PFHpA, PFOA, PFBS)은 현장 토양이 허용하는 어떤 선형 평형 Kd로도 수확 후 토양 농도가 설명되지 않는다(−0.33 ~ −0.51 log10). 장쇄와 PFOS에서는 노출 경로가 세 기관 모두의 1위 입력이다."));
body.push(spacer());

// --- 14. 기록 ---
body.push(h("14. 기록", HeadingLevel.HEADING_1));
body.push(bullet("기록지는 별도 파일 「PFAS–벼 시료 채취 기록지」를 인쇄해 쓴다(R-1 ~ R-8)."));
body.push(bullet("회색 옅은 글씨는 기입 예시다. 그 서식에 맞춰 적는다."));
body.push(bullet("현장에서 적은 종이는 당일 사진으로 남기고, 전산 입력 시 원본 종이도 보관한다."));
body.push(bullet("“측정하지 않음”과 “0”을 구분해 적는다. 빈칸으로 두지 않는다."));
body.push(spacer());

body.push(h("15. 출처", HeadingLevel.HEADING_1));
body.push(p([t("절차의 근거가 된 논문(쪽·인용은 docs/rice_sample_processing_KR.md §1에 있다):", { size: 19 })]));
body.push(bullet([t("Kim et al. 2001 ", { size: 18 }), t("New Phytol. 150:223–229", { size: 18, italics: true }), t("  10.1046/j.1469-8137.2001.00111.x", { size: 18, color: GREY })]));
body.push(bullet([t("Kim et al. 2003 ", { size: 18 }), t("Global Change Biol. 9:826–837", { size: 18, italics: true }), t("  10.1046/j.1365-2486.2003.00641.x", { size: 18, color: GREY })]));
body.push(bullet([t("Sasaki et al. 2005 ", { size: 18 }), t("Plant Cell Physiol. 46:1704–1712", { size: 18, italics: true })]));
body.push(bullet([t("Yang et al. 2006 ", { size: 18 }), t("Field Crops Res. 98:12–19", { size: 18, italics: true })]));
body.push(bullet([t("Gao et al. 2021 ", { size: 18 }), t("Agric. Water Manage. 250:106864", { size: 18, italics: true })]));
body.push(bullet([t("Tang et al. 2026 ", { size: 18 }), t("J. Hazard. Mater. 502:141017", { size: 18, italics: true }), t("  10.1016/j.jhazmat.2025.141017", { size: 18, color: GREY })]));
body.push(bullet([t("Li et al. 2025 ", { size: 18 }), t("J. Hazard. Mater. 492:138256", { size: 18, italics: true }), t("  10.1016/j.jhazmat.2025.138256", { size: 18, color: GREY })]));
body.push(bullet([t("Yamazaki et al. 2023 ", { size: 18 }), t("Environ. Sci. Technol. 57:4208–4218", { size: 18, italics: true }), t("  10.1021/acs.est.2c08767", { size: 18, color: GREY })]));
body.push(bullet([t("Kim et al. 2019 ", { size: 18 }), t("Sci. Total Environ. 671:714–721", { size: 18, italics: true }), t("  10.1016/j.scitotenv.2019.03.240", { size: 18, color: GREY })]));
body.push(bullet([t("Liu et al. 2023 ", { size: 18 }), t("Sci. Total Environ. 858:159826", { size: 18, italics: true }), t("  10.1016/j.scitotenv.2022.159826", { size: 18, color: GREY })]));
body.push(bullet([t("Bouman et al. 2001, ORYZA2000 매뉴얼 · Bouman & van Laar 2006 ", { size: 18 }), t("Agric. Syst. 87:249–273", { size: 18, italics: true })]));
body.push(bullet([t("Tanaka et al. 2022 (층별 건물중 프로파일) · Ansari et al. 2017 (왕겨 비율) · Yoshida 1981 (왕겨 비율 11품종) · Hayashi & Chino 1990 (사부 수액)", { size: 18 })]));

// =============================================================================
const doc = new Document({
  creator: "PFAS-rice model",
  title: "PFAS–벼 시료 채취·전처리 표준작업지침",
  description: "포장 1작기 SOP (docs/rice_sample_processing_KR.md §3, 개정 4 기준)",
  styles: {
    default: {
      document: { run: { font: KO, size: 20, color: INK },
                 paragraph: { spacing: { line: 276, lineRule: LineRuleType.AUTO } } },
      title: { run: { font: KO, size: 40, bold: true },
               paragraph: { spacing: { before: 0, after: 200 }, keepNext: true } },
      heading1: { run: { font: KO, size: 28, bold: true, color: "1F3864" },
                  paragraph: { spacing: { before: 320, after: 140 }, keepNext: true } },
      heading2: { run: { font: KO, size: 23, bold: true, color: "2E5B8A" },
                  paragraph: { spacing: { before: 240, after: 100 }, keepNext: true } },
      heading3: { run: { font: KO, size: 21, bold: true },
                  paragraph: { spacing: { before: 180, after: 80 }, keepNext: true } },
    },
  },
  numbering: {
    config: [
      { reference: "sop-bullet",
        levels: [
          { level: 0, format: LevelFormat.BULLET, text: "•", alignment: AlignmentType.LEFT,
            style: { paragraph: { indent: { left: 420, hanging: 220 } },
                     run: { font: KO, size: 20 } } },
          { level: 1, format: LevelFormat.BULLET, text: "–", alignment: AlignmentType.LEFT,
            style: { paragraph: { indent: { left: 760, hanging: 220 } },
                     run: { font: KO, size: 20 } } },
        ] },
      { reference: "sop-steps",
        levels: [
          { level: 0, format: LevelFormat.DECIMAL, text: "%1.", alignment: AlignmentType.START,
            style: { paragraph: { indent: { left: 420, hanging: 280 } },
                     run: { font: KO, size: 20 } } },
        ] },
    ],
  },
  sections: [{
    properties: { page: { margin: { top: MARGIN, right: MARGIN, bottom: MARGIN, left: MARGIN } } },
    footers: {
      default: new Footer({
        children: [new Paragraph({
          alignment: AlignmentType.CENTER,
          children: [new TextRun({ children: [PageNumber.CURRENT], font: KO, size: 17, color: GREY })],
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
