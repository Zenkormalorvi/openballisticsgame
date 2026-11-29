// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Keeps the npm package's version identical to the Cargo workspace
// version, the single source of truth (`[workspace.package] version` in
// the root Cargo.toml). Writes the version into the package's
// package.json, its entry in package-lock.json and src/version.ts.
//
// Usage:
//   node scripts/sync-version.mjs          write the version
//   node scripts/sync-version.mjs --check  fail if any copy differs

import { readFileSync, writeFileSync } from "node:fs";

const root = new URL("../", import.meta.url);
const file = (path) => new URL(path, root);
const check = process.argv.includes("--check");

function workspaceVersion() {
  const toml = readFileSync(file("Cargo.toml"), "utf8");
  let inSection = false;
  for (const raw of toml.split(/\r?\n/)) {
    const line = raw.trim();
    if (line.startsWith("[")) {
      inSection = line === "[workspace.package]";
      continue;
    }
    const match = inSection && line.match(/^version\s*=\s*"([^"]+)"/);
    if (match) return match[1];
  }
  throw new Error("no version in [workspace.package] of Cargo.toml");
}

const version = workspaceVersion();
const packageJsonPath = file("packages/openballistics/package.json");
const lockPath = file("package-lock.json");
const versionTsPath = file("packages/openballistics/src/version.ts");

const versionTs = `// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Written by scripts/sync-version.mjs from the Cargo workspace version.
// Do not edit by hand.

/** The version of this package, identical to the Rust library's version. */
export const VERSION = "${version}";
`;

const packageJson = JSON.parse(readFileSync(packageJsonPath, "utf8"));
const lock = JSON.parse(readFileSync(lockPath, "utf8"));
const lockEntry = lock.packages?.["packages/openballistics"];
if (!lockEntry) throw new Error("package-lock.json has no entry for packages/openballistics");
let currentTs = "";
try {
  currentTs = readFileSync(versionTsPath, "utf8");
} catch {
  // Missing: written below, or reported by --check.
}

const stale = [];
if (packageJson.version !== version) stale.push(`package.json has ${packageJson.version}`);
if (lockEntry.version !== version) stale.push(`package-lock.json has ${lockEntry.version}`);
if (currentTs !== versionTs) stale.push("src/version.ts is out of date");

if (check) {
  if (stale.length > 0) {
    console.error(`npm package version differs from Cargo workspace version ${version}:`);
    for (const s of stale) console.error(`  ${s}`);
    console.error("run: node scripts/sync-version.mjs");
    process.exit(1);
  }
  console.log(`npm package version matches Cargo workspace version ${version}`);
} else {
  packageJson.version = version;
  lockEntry.version = version;
  writeFileSync(packageJsonPath, `${JSON.stringify(packageJson, null, 2)}\n`);
  writeFileSync(lockPath, `${JSON.stringify(lock, null, 2)}\n`);
  writeFileSync(versionTsPath, versionTs);
  console.log(`npm package version set to ${version}`);
}
