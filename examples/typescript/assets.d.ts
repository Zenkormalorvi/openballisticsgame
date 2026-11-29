// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// A `.wasm` import resolves to the URL of the emitted file (esbuild's
// `file` loader).
declare module "*.wasm" {
  const url: string;
  export default url;
}
