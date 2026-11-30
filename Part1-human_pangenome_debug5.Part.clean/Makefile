ROOT_DIR := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
export BIN_DIR := $(ROOT_DIR)/bin

.PHONY: all debug clean
all: | $(BIN_DIR)
	$(MAKE) -C src release
debug: | $(BIN_DIR)
	$(MAKE) -C src debug
$(BIN_DIR):
	mkdir -p "$@"
clean:
	$(MAKE) -C src clean
