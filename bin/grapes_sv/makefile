CXX ?= g++
CC ?= gcc
PKG_CONFIG ?= pkg-config
CXXFLAGS ?= -O3 -Wall -Wextra
LDFLAGS ?= -static
# Use the same modern HTSlib prefix and BamReader header as TargetDepth.
HTSLIB_PREFIX ?= $(if $(wildcard ../TargetDepth/.build/htslib-1.25/lib/pkgconfig/htslib.pc),$(abspath ../TargetDepth/.build/htslib-1.25))
ifneq ($(strip $(HTSLIB_PREFIX)),)
HTSLIB_PC := $(abspath $(HTSLIB_PREFIX))/lib/pkgconfig/htslib.pc
else
HTSLIB_PC := htslib
endif
HTSLIB_CFLAGS := $(shell $(PKG_CONFIG) --cflags $(HTSLIB_PC) 2>/dev/null)
HTSLIB_LIBS := $(shell $(PKG_CONFIG) --static --libs $(HTSLIB_PC) 2>/dev/null)

BUILD_DIR := .build/grapes_sv2
SOURCES := $(wildcard src/*.cpp)
OBJS := $(patsubst src/%.cpp,$(BUILD_DIR)/%.o,$(SOURCES))
CONFIG := $(BUILD_DIR)/build-config

# fermi-lite is compiled here, from the copy that SeqLib includes.
FERMI_DIR ?= ../SeqLib/fermi-lite
FERMI_BUILD_DIR := .build/fermi-lite
FERMI_SOURCES := kthread misc bseq htab bfc rle rope mrope rld0 unitig mag bubble f_ksw
FERMI_OBJS := $(patsubst %,$(FERMI_BUILD_DIR)/%.o,$(FERMI_SOURCES))
# -fcommon: rle.h defines a table in every file that includes it, which GCC 10
# and later reject without it.
FERMI_CFLAGS ?= -O2 -w -fcommon

.PHONY: all install clean check-htslib FORCE grapes_sv2
all: grapes_sv2
install: grapes_sv2
check-htslib:
	@$(PKG_CONFIG) --atleast-version=1.17 $(HTSLIB_PC) || { echo 'HTSlib >= 1.17 required; use bin/TargetDepth/build_htslib.sh'; exit 1; }
$(BUILD_DIR) $(FERMI_BUILD_DIR):
	mkdir -p $@
$(CONFIG): FORCE | $(BUILD_DIR) check-htslib
	@printf '%s\n' '$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(LDFLAGS) $(HTSLIB_CFLAGS) $(HTSLIB_LIBS) $(OBJS)' > $@.tmp
	@cmp -s $@.tmp $@ || cp $@.tmp $@
	@rm -f $@.tmp
$(FERMI_BUILD_DIR)/%.o: $(FERMI_DIR)/%.c | $(FERMI_BUILD_DIR)
	$(CC) $(FERMI_CFLAGS) -c $< -o $@
$(BUILD_DIR)/%.o: src/%.cpp $(CONFIG)
	$(CXX) $(CPPFLAGS) $(HTSLIB_CFLAGS) -I../TargetDepth/src -I$(FERMI_DIR) $(CXXFLAGS) -std=c++17 -fopenmp -MMD -MP -c $< -o $@
$(BUILD_DIR)/grapes_sv2: $(OBJS) $(FERMI_OBJS) $(CONFIG)
	$(CXX) $(CXXFLAGS) -fopenmp $(LDFLAGS) $(OBJS) $(FERMI_OBJS) $(HTSLIB_LIBS) -lz -lm -lpthread -o $@
grapes_sv2: $(BUILD_DIR)/grapes_sv2
	cp $< $@
clean:
	rm -rf .build
-include $(OBJS:.o=.d)
