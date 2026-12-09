// subtract 20 points for API and Python API pages
Scorer.score = ([docname, , anchor, , score, , kind]) => {
  const pythonApi = docname.startsWith("pymach3/generated/") ||
    (docname.startsWith("pymach3/") && (
      kind === "object" || anchor.startsWith("#pyMaCh3.") ||
      anchor.startsWith("#module-pyMaCh3.") || anchor === "#api-reference"
    ));
  return docname.startsWith("api/") || pythonApi ? score - 20 : score;
};
