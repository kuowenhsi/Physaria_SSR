import { join, dirname } from "node:path";
import { readFile, writeFile } from "node:fs/promises";
import { Workbook, SpreadsheetFile } from "@oai/artifact-tool";

const data = JSON.parse(await readFile(join(dirname(process.argv[2]), "data.json"), "utf8"));
const wb = Workbook.create();
const sheet = wb.worksheets.add("AMOVA");
sheet.showGridLines = false;
const cell = (ref) => sheet.getRange(ref);
const band = (row, value) => {
  const range = cell(`B${row}:G${row}`);
  range.merge();
  cell(`B${row}`).values = [[value]];
  return range;
};
cell("B2:G38").format.font.name = "Helvetica Neue";
cell("B2:G38").format.font.size = 10;
for (const [column, width] of Object.entries({ A: 2, B: 43, C: 7, D: 13, E: 13, F: 24, G: 17 })) {
  cell(`${column}:${column}`).format.columnWidth = width;
}
const title = band(2, data.title);
title.format.font.size = 14;
title.format.font.bold = true;
title.format.rowHeight = 24;
band(3, data.subtitle).format.rowHeight = 19;
cell("B5:G5").values = [data.header];
cell("B5:G5").format.fill = "#DDE4E9";
cell("B5:G5").format.font.bold = true;
cell("B5:G5").format.rowHeight = 21;
let row = 6;
for (const [heading, rows] of data.blocks) {
  const group = band(row++, heading);
  group.format.fill = "#EDF1F3";
  group.format.font.bold = true;
  group.format.wrapText = true;
  group.format.rowHeight = 23;
  for (const [label, df, ss, variance, pct, index, f] of rows) {
    cell(`B${row}:G${row}`).values = [[label, df, ss, null, variance, f]];
    if (f !== null) cell(`E${row}`).formulas = [[`=D${row}/C${row}`]];
    cell(`D${row}:E${row}`).setNumberFormat("0.000");
    cell(`F${row}`).setNumberFormat(`0.00000" (${f === null ? "100" : pct.toFixed(2)}%)"`);
    if (f !== null) cell(`G${row}`).setNumberFormat(`"${index} = "0.00000`);
    else cell(`B${row}:G${row}`).format.font.bold = true;
    row++;
  }
}
row++;
for (const note of data.notes) {
  const line = band(row++, note);
  line.format.wrapText = true;
  line.format.rowHeight = 31;
}
sheet.freezePanes.freezeRows(5);
const xlsx = await SpreadsheetFile.exportXlsx(wb);
await xlsx.save(process.argv[2]);
const preview = await wb.render({ sheetName: "AMOVA", range: "A1:G38", scale: 1, format: "png" });
await writeFile(join(dirname(process.argv[2]), "workbook.png"), new Uint8Array(await preview.arrayBuffer()));
