const fs=require('fs');const {Document,Packer,Paragraph,TextRun}=require('docx');
const P=(t,b=false)=>new Paragraph({spacing:{after:100},children:[new TextRun({text:t,font:'Times New Roman',size:22,bold:b})]});
const L=['Medical Oncology upload guide','',
'Article type: Original Article.',
'Upload as "Manuscript": Manuscript_*.docx (figures and Table 1 embedded).',
'Upload as "Figure": Figures/Fig1.tif to Fig5.tif (600 dpi, 174 mm width), in order.',
'Upload as "Supplementary Material": ESM_1.docx. The journal asks for text supplements as PDF; save it as PDF from Word (File, Save As, PDF) and name it ESM_1.pdf before upload.',
'Upload as "Cover Letter": Cover_Letter_*.docx.',
'Optional: Optional/Graphical_abstract.tif (not AI-generated; built from the analysis data).','',
'Before upload, fill in:',
'1. Institutional e-mail on the title page of the manuscript, in ESM_1 and in the cover letter. If you submit from a personal address, keep the cover-letter paragraph explaining why and put the letter on university letterhead; otherwise delete that paragraph.',
'2. The date in the cover letter.',
'3. ORCID in the submission system (required for the corresponding author).',
'4. Author contributions and competing interests must also be entered in the submission interface.','',
'Before submission, confirm:',
'5. GDSC permission for the CB-839 (drug ID 1964) data. Without it, do not submit the GDSC2 replication.',
'6. The AI-use statement in Methods is accurate.',
'7. The GitHub repository is public (linked in the manuscript).',
'8. The OSF registration timestamp is before 18:55 on 4 November 2026.','',
'At acceptance: choose the subscription route (no open-access fee).'];
const doc=new Document({sections:[{properties:{page:{size:{width:11906,height:16838}}},children:L.map((t,i)=>P(t,i===0||t.startsWith('Before')))}]});
Packer.toBuffer(doc).then(b=>fs.writeFileSync(process.argv[2],b));
