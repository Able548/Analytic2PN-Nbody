ifeq ($(origin CC),default)
CC = gcc
endif
AR ?= ar
CFLAGS ?= -O2 -std=c11 -frounding-math -Wall -Wextra
BUILD_DIR ?= build

OBJECTS = $(BUILD_DIR)/analytic_nonclosed.o $(BUILD_DIR)/closed.o
LIBRARY = $(BUILD_DIR)/libanalytic_2pn.a

.PHONY: all

all: $(LIBRARY)

$(BUILD_DIR):
# cmd.exe expands %OS% and mkdir creates parent directories by default.
ifeq ($(shell echo %OS%),Windows_NT)
	if not exist "$@" mkdir "$@"
else
	mkdir -p "$@"
endif

$(BUILD_DIR)/analytic_nonclosed.o: src/analytic_nonclosed.c src/closed_internal.h include/acceleration_2PN.h | $(BUILD_DIR)
	$(CC) -Iinclude $(CPPFLAGS) $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/closed.o: src/closed.c src/closed_internal.h include/acceleration_2PN.h | $(BUILD_DIR)
	$(CC) -Iinclude $(CPPFLAGS) $(CFLAGS) -c $< -o $@

$(LIBRARY): $(OBJECTS)
	$(AR) rcs $@ $^
