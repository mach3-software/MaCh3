const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");

const source = fs.readFileSync(
  path.join(__dirname, "../_static/diagram-theme.js"), "utf8",
);
const styles = [];
const diagram = {
  classList: { contains: (name) => name === "inheritance" },
  contentDocument: {
    querySelector: () => ({
      querySelector: () => styles[0],
      append: (style) => styles.push(style),
    }),
    createElementNS: () => ({}),
  },
  addEventListener: () => {},
};
const document = {
  documentElement: { dataset: { theme: "dark" } },
  addEventListener: (_, callback) => callback(),
  querySelectorAll: () => [diagram],
};
let updateTheme;
vm.runInNewContext(source, {
  document,
  getComputedStyle: () => ({ getPropertyValue: () => "#aaa" }),
  MutationObserver: class {
    constructor(callback) { updateTheme = callback; }
    observe() {}
  },
});
assert.match(styles[0].textContent, /\.edge \[stroke="black" i\].*stroke: #fff/);
assert.match(styles[0].textContent, /\.edge \[fill="black" i\].*fill: #fff/);
document.documentElement.dataset.theme = "light";
updateTheme();
assert.doesNotMatch(styles[0].textContent, /\.edge \[stroke="black" i\]/);
