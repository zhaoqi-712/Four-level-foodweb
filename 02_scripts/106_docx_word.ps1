# 106_docx_word.ps1 — called by 106_manuscript_docx.R. Opens the HTML in Word, applies submission layout, saves as .docx.
param([string]$In, [string]$Out)
$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0
try {
  $doc = $word.Documents.Open($In, $false, $true)
  $doc.Content.Font.Name = "Arial"
  $doc.Content.ParagraphFormat.LineSpacingRule = 2          # wdLineSpaceDouble
  $doc.Content.ParagraphFormat.SpaceAfter = 6
  foreach ($s in $doc.Sections) {
    $s.PageSetup.LineNumbering.Active = -1
    $s.PageSetup.LineNumbering.RestartMode = 2              # wdRestartContinuous
    $s.PageSetup.LineNumbering.CountBy = 1
    $s.PageSetup.TopMargin = 72; $s.PageSetup.BottomMargin = 72; $s.PageSetup.LeftMargin = 72; $s.PageSetup.RightMargin = 72
    $null = $s.Footers.Item(1).PageNumbers.Add(1, $true)    # centred page numbers
  }
  try { $doc.ActiveWindow.View.Type = 3 } catch {}          # print layout
  $doc.SaveAs2($Out, 16)                                    # wdFormatDocumentDefault (.docx)
  $doc.Close($false)
  "saved"
} finally {
  $word.Quit()
  [System.Runtime.InteropServices.Marshal]::ReleaseComObject($word) | Out-Null
}
