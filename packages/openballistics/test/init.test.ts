// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

import { describe, expect, it } from "vitest";
import { OpenBallisticsError, VERSION, airAt, init, isInitialized, libraryVersion } from "../src/index.js";

describe("init", () => {
  it("rejects calls before initialization with a clear error", () => {
    expect(isInitialized()).toBe(false);
    let thrown: unknown;
    try {
      airAt({ kind: "standard" }, 0);
    } catch (error) {
      thrown = error;
    }
    expect(thrown).toBeInstanceOf(OpenBallisticsError);
    expect((thrown as OpenBallisticsError).kind).toBe("NotInitialized");
    expect((thrown as OpenBallisticsError).message).toMatch(/init\(\)/);
  });

  it("is idempotent", async () => {
    const first = init();
    const second = init();
    expect(second).toBe(first);
    await first;
    await init();
    expect(isInitialized()).toBe(true);
    expect(init()).toBe(first);
  });

  it("exposes the same version as the Rust library", async () => {
    await init();
    expect(VERSION).toBe(libraryVersion());
    expect(VERSION).toMatch(/^\d+\.\d+\.\d+/);
  });
});
