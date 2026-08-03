.PHONY: test wasm dev build check

test:
	cargo test
	cargo test --release

# Rebuild the committed wasm artifact and the golden file the viewer diffs
# against. Run this after any change to crates/.
wasm:
	wasm-pack build crates/wasm --target web --out-dir ../../web/src/wasm --release
	rm -f web/src/wasm/.gitignore
	cp crates/kernel/tests/golden/disc_seed42.txt web/public/golden/

dev: wasm
	cd web && npm install && npm run dev

build: wasm
	cd web && npm install && npm run build

# Everything that must pass before a deploy.
check: test wasm
	cd web && npm install && npm run build
	@echo "ok"
