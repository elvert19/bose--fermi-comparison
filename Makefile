CC      ?= gcc
CFLAGS  ?= -std=gnu99 -O2 -Wall -Wextra -Wshadow
CPPFLAGS += -Iinclude -MMD -MP
LDLIBS  = -lm
BUILD   = build

CORE_SRC   = $(wildcard src/core/*.c)
PHYS_SRC   = $(wildcard src/physics/*.c)
REPORT_SRC = $(wildcard src/report/*.c)
APP_SRC    = $(wildcard src/app/*.c)
TEST_SRC   = $(wildcard tests/*.c)

obj = $(patsubst %.c,$(BUILD)/%.o,$(1))

LIB_PHYS   = $(BUILD)/libqs_physics.a
LIB_REPORT = $(BUILD)/libqs_report.a
APP        = $(BUILD)/quantum_stats
TESTS      = $(BUILD)/quantum_stats_tests

.PHONY: all test check asan run plots clean
all: $(APP) $(TESTS)

$(LIB_PHYS): $(call obj,$(CORE_SRC) $(PHYS_SRC))
	ar rcs $@ $^
$(LIB_REPORT): $(call obj,$(REPORT_SRC))
	ar rcs $@ $^
$(APP): $(call obj,$(APP_SRC)) $(LIB_REPORT) $(LIB_PHYS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)
$(TESTS): $(call obj,$(TEST_SRC)) $(LIB_PHYS)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/tests/%.o: tests/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) -Itests $(CFLAGS) -c $< -o $@
$(BUILD)/src/app/%.o: src/app/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) -Isrc/app $(CFLAGS) -c $< -o $@
$(BUILD)/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

test: $(TESTS)
	$(TESTS)

check:
	sh tools/check_deps.sh

asan:
	$(MAKE) BUILD=build-asan CFLAGS="-std=gnu99 -O1 -g -Wall -Wextra -Wshadow -fsanitize=address,undefined -fno-omit-frame-pointer" all
	build-asan/quantum_stats_tests
	build-asan/quantum_stats all -o build-asan/out >/dev/null

run: $(APP)
	$(APP) all -o out

plots:
	python3 tools/plot.py out

clean:
	rm -rf build build-asan

-include $(shell find $(BUILD) -name '*.d' 2>/dev/null)
