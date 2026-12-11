// Every JavaScript example in the documentation runs (as the pycon blocks
// do in bindings/python/tests/test_docs.py).
//
// - The ```js blocks of a file run in order as one module, in a directory
//   where de440s.bsp is the test kernel; a ```text block right after a js
//   block is what that block must print.
// - Blocks marked ```js browser need a browser; they are only parsed.

import assert from "node:assert/strict";
import { execFileSync } from "node:child_process";
import { mkdirSync, mkdtempSync, readFileSync, readdirSync, rmSync, symlinkSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join, relative } from "node:path";
import { test } from "node:test";

import { DE440S, ROOT, needsKernel } from "./helpers.mjs";

const DOCS = [
  join(ROOT, "README.md"),
  join(ROOT, "bindings", "wasm", "README.md"),
  ...readdirSync(join(ROOT, "docs"))
    .filter((f) => f.endsWith(".md"))
    .sort()
    .map((f) => join(ROOT, "docs", f)),
];
const FENCE = /^```(\w*)([^\n]*)\n(.*?)^```$/gms;
const MARK = "\u0000ephetron-docs-block";
// Generated modules live inside the package, so that "ephetron" resolves to it.
const WORK = join(ROOT, "bindings", "wasm", "test", ".docs");

function blocks(path) {
  return [...readFileSync(path, "utf8").matchAll(FENCE)].map((m) => ({
    lang: m[1],
    tags: m[2].trim().split(/\s+/).filter(Boolean),
    code: m[3],
    line: readFileSync(path, "utf8").slice(0, m.index).split("\n").length,
  }));
}

/**
 * One module from the blocks: imports gathered at the top (named imports
 * from one source merged), each block in its own scope-sharing section
 * followed by a marker on stdout.
 */
function program(js) {
  const named = new Map();
  const other = new Set();
  const bodies = js.map((b) =>
    b.code
      .split("\n")
      .filter((line) => {
        const m = /^import \{([^}]*)\} from ("[^"]+");$/.exec(line);
        if (m) {
          const names = named.get(m[2]) ?? new Set();
          for (const n of m[1].split(",")) if (n.trim()) names.add(n.trim());
          named.set(m[2], names);
          return false;
        }
        if (line.startsWith("import ")) {
          other.add(line);
          return false;
        }
        return true;
      })
      .join("\n"),
  );
  const imports = [...other, ...[...named].map(([src, names]) => `import { ${[...names].join(", ")} } from ${src};`)];
  return [...imports, ...bodies.map((body) => `${body}\nconsole.log(${JSON.stringify(MARK)});`)].join("\n");
}

for (const path of DOCS) {
  const name = relative(ROOT, path);
  const all = blocks(path);
  const js = all.filter((b) => b.lang === "js");
  if (js.length === 0) continue;

  test(`${name}: browser examples parse`, () => {
    for (const b of js.filter((b) => b.tags.includes("browser"))) {
      mkdirSync(WORK, { recursive: true });
      const file = join(WORK, "browser.mjs");
      writeFileSync(file, b.code);
      execFileSync(process.execPath, ["--check", file], { stdio: "pipe" });
    }
  });

  test(`${name}: examples run and print what is shown`, { skip: needsKernel }, () => {
    const run = js.filter((b) => !b.tags.length);
    if (!run.length) return;
    mkdirSync(WORK, { recursive: true });
    const file = join(WORK, `${name.replaceAll("/", "_")}.mjs`);
    writeFileSync(file, program(run));
    const cwd = mkdtempSync(join(tmpdir(), "ephetron-docs-"));
    try {
      symlinkSync(DE440S, join(cwd, "de440s.bsp"));
      const out = execFileSync(process.execPath, [file], { cwd, encoding: "utf8", stdio: ["ignore", "pipe", "inherit"] });
      const outputs = out.split(`${MARK}\n`);
      assert.equal(outputs.length, run.length + 1, "every block ran");
      run.forEach((b, i) => {
        const next = all[all.indexOf(b) + 1];
        const shown = next?.lang === "text" ? next.code : "";
        assert.equal(outputs[i].trimEnd(), shown.trimEnd(), `${name}:${b.line}: the output shown`);
      });
    } finally {
      rmSync(cwd, { recursive: true, force: true });
    }
  });
}
