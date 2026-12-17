// 检查桌面端、CLI 与 Release 标签版本是否一致。
// Author: Jiwen Zhao (https://github.com/CropCoder)
// 用法：node scripts/S1-Check-Versions-V1.mjs [vX.Y.Z]

import fs from "node:fs";
import path from "node:path";
import process from "node:process";
import { fileURLToPath } from "node:url";

const scriptDir = path.dirname(fileURLToPath(import.meta.url));
const repoRoot = path.resolve(scriptDir, "../..");

function read(relativePath) {
  return fs.readFileSync(path.join(repoRoot, relativePath), "utf8");
}

function cargoVersion(relativePath) {
  const text = read(relativePath);
  const match = text.match(/^version\s*=\s*"([^"]+)"/m);
  if (!match) throw new Error(`Cannot find package version in ${relativePath}`);
  return match[1];
}

function matchedVersion(relativePath, pattern, label) {
  const match = read(relativePath).match(pattern);
  if (!match) throw new Error(`Cannot find ${label} in ${relativePath}`);
  return match[1].replace(/^v/, "");
}

function pathDependencyVersions() {
  const versions = {};
  const ignored = new Set(["node_modules", "target", "dist", ".git"]);
  const visit = (relativeDir) => {
    for (const entry of fs.readdirSync(path.join(repoRoot, relativeDir), {
      withFileTypes: true,
    })) {
      if (ignored.has(entry.name)) continue;
      const relativePath = path.posix.join(relativeDir, entry.name);
      if (entry.isDirectory()) {
        visit(relativePath);
      } else if (entry.name === "Cargo.toml") {
        for (const match of read(relativePath).matchAll(
          /= \{ path = "[^"]+", version = "([^"]+)" \}/g,
        )) {
          versions[`${relativePath}: path dependency`] = match[1];
        }
      }
    }
  };
  visit(".");
  return versions;
}

const jsonVersions = {
  "app/package.json": JSON.parse(read("app/package.json")).version,
  "app/package-lock.json": JSON.parse(read("app/package-lock.json")).version,
  "app/src-tauri/tauri.conf.json": JSON.parse(
    read("app/src-tauri/tauri.conf.json"),
  ).version,
};

const cargoVersions = {
  "Cargo.toml": cargoVersion("Cargo.toml"),
  "app/src-tauri/Cargo.toml": cargoVersion("app/src-tauri/Cargo.toml"),
};

const textVersions = {
  "README.md": matchedVersion(
    "README.md",
    /!\[Version\]\([^)]*version-([0-9]+\.[0-9]+\.[0-9]+)-green\.svg\)/,
    "Version badge",
  ),
  "docs/index.html": matchedVersion(
    "docs/index.html",
    /<span class="ver">v([0-9]+\.[0-9]+\.[0-9]+)<\/span>/,
    "current homepage version",
  ),
  "docs/doc.html": matchedVersion(
    "docs/doc.html",
    /<span class="ver">v([0-9]+\.[0-9]+\.[0-9]+)<\/span>/,
    "current documentation version",
  ),
  "skills/fastnlr/scripts/install_fastnlr.sh": matchedVersion(
    "skills/fastnlr/scripts/install_fastnlr.sh",
    /version="\$\{1:-v([0-9]+\.[0-9]+\.[0-9]+)\}"/,
    "default Unix installer version",
  ),
  "conda/fastnlr/meta.yaml": matchedVersion(
    "conda/fastnlr/meta.yaml",
    /{% set version = "([0-9]+\.[0-9]+\.[0-9]+)" %}/,
    "conda recipe version",
  ),
  "app/src/lib/bridge.ts": matchedVersion(
    "app/src/lib/bridge.ts",
    /version: "([0-9]+\.[0-9]+\.[0-9]+)"/,
    "browser runtime fallback version",
  ),
  "app/src/components/AppShell.tsx": matchedVersion(
    "app/src/components/AppShell.tsx",
    /\?\? "([0-9]+\.[0-9]+\.[0-9]+)"/,
    "desktop footer fallback version",
  ),
};

const versions = {
  ...jsonVersions,
  ...cargoVersions,
  ...textVersions,
  ...pathDependencyVersions(),
};
const expected = process.argv[2]?.replace(/^v/, "");
const unique = new Set(Object.values(versions));

if (unique.size !== 1 || (expected && !unique.has(expected))) {
  console.error("Version mismatch detected:");
  for (const [file, version] of Object.entries(versions)) {
    console.error(`  ${file}: ${version}`);
  }
  if (expected) console.error(`  release tag: ${expected}`);
  process.exit(1);
}

console.log(`Version check passed: ${expected ?? [...unique][0]}`);
