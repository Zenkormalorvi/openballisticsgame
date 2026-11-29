// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Checks the browser bundle built by `npm run bundle`: the WebAssembly
// asset is emitted next to the script, and the script runs when the asset
// is fetched by URL. A browser is stood in for by a `fetch` that serves
// files from the bundle directory, so the bundle loads the module the way
// a page would.

import { readFile, readdir } from "node:fs/promises";

const dist = new URL("./dist/", import.meta.url);
const files = await readdir(dist);
const wasm = files.filter((f) => f.endsWith(".wasm"));
if (wasm.length !== 1 || !files.includes("browser.js")) {
  console.error(`expected browser.js and one .wasm asset in dist/, found: ${files.join(", ")}`);
  process.exit(1);
}

const script = await readFile(new URL("browser.js", dist), "utf8");
// The Node-only loading path must stay behind a computed import, so that
// browser bundlers never try to resolve a Node module.
if (/from\s*["']node:|import\(\s*["']node:|require\(\s*["']node:/.test(script)) {
  console.error("the bundle references Node modules statically");
  process.exit(1);
}

const fetched = [];
globalThis.fetch = async (input) => {
  const url = new URL(String(input), dist);
  fetched.push(url.pathname.split("/").pop());
  const bytes = await readFile(url);
  return new Response(bytes, { headers: { "Content-Type": "application/wasm" } });
};

await import(new URL("browser.js", dist).href);

if (fetched.length !== 1 || fetched[0] !== wasm[0]) {
  console.error(`expected the bundle to fetch ${wasm[0]}, it fetched: ${fetched.join(", ")}`);
  process.exit(1);
}
console.log(`bundle ok: dist/browser.js loads ${wasm[0]}`);
