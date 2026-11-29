// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Fails unless every npm package in package-lock.json, including
// development and optional dependencies, has a license on the allowlist.
// The project's own workspace packages must be MPL-2.0.
//
// Usage: node scripts/check-npm-licenses.mjs [path/to/package-lock.json]

import { readFileSync } from "node:fs";

const ALLOWED = new Set([
  "MIT",
  "Apache-2.0",
  "BSD-2-Clause",
  "BSD-3-Clause",
  "ISC",
  "0BSD",
  "BlueOak-1.0.0",
  "CC0-1.0",
  "Zlib",
]);

const lockPath = process.argv[2] ?? new URL("../package-lock.json", import.meta.url);
const lock = JSON.parse(readFileSync(lockPath, "utf8"));
const packages = lock.packages ?? {};

// Evaluates an SPDX expression made of identifiers, AND, OR and
// parentheses: OR needs one allowed alternative, AND needs all.
function allowed(expression) {
  const tokens = expression.replace(/[()]/g, (p) => ` ${p} `).trim().split(/\s+/);
  let i = 0;
  function primary() {
    const token = tokens[i++];
    if (token === "(") {
      const value = or();
      if (tokens[i++] !== ")") throw new Error(`unbalanced parentheses in "${expression}"`);
      return value;
    }
    if (token === undefined) throw new Error(`incomplete expression "${expression}"`);
    return ALLOWED.has(token);
  }
  function and() {
    let value = primary();
    while (tokens[i] === "AND") {
      i++;
      value = primary() && value;
    }
    return value;
  }
  function or() {
    let value = and();
    while (tokens[i] === "OR") {
      i++;
      value = and() || value;
    }
    return value;
  }
  const value = or();
  if (i !== tokens.length) throw new Error(`unexpected token in "${expression}"`);
  return value;
}

let failures = 0;
let checked = 0;
for (const [path, entry] of Object.entries(packages)) {
  if (path === "" || entry.link) continue;
  const own = !path.includes("node_modules/");
  const license = entry.license;
  let ok;
  if (own) {
    ok = license === "MPL-2.0";
  } else {
    try {
      ok = typeof license === "string" && allowed(license);
    } catch (error) {
      ok = false;
      console.error(`${path}: ${error.message}`);
    }
  }
  checked++;
  if (!ok) {
    failures++;
    console.error(`${path}@${entry.version ?? "?"}: license ${JSON.stringify(license)} is not allowed`);
  }
}

if (failures > 0) {
  console.error(`${failures} of ${checked} packages have a license outside the allowlist`);
  process.exit(1);
}
console.log(`all ${checked} packages have allowed licenses`);
