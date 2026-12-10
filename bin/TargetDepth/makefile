
CXX ?= g++
PKG_CONFIG ?= pkg-config
CXXFLAGS ?= -O2
LDFLAGS ?= -static
LDLIBS ?= -lboost_program_options

# Use an installed modern HTSlib, or a private prefix from build_htslib.sh.
HTSLIB_PREFIX ?= $(if $(wildcard .build/htslib-1.25/lib/pkgconfig/htslib.pc),$(abspath .build/htslib-1.25))
ifneq ($(strip $(HTSLIB_PREFIX)),)
HTSLIB_PC := $(abspath $(HTSLIB_PREFIX))/lib/pkgconfig/htslib.pc
else
HTSLIB_PC := htslib
endif
HTSLIB_CFLAGS := $(shell $(PKG_CONFIG) --cflags $(HTSLIB_PC) 2>/dev/null)
HTSLIB_LIBS := $(shell $(PKG_CONFIG) --static --libs $(HTSLIB_PC) 2>/dev/null)

BUILD_DIR := .build/targetdepth
OBJS := $(BUILD_DIR)/TargetDepth.o $(BUILD_DIR)/ExtractDepth.o
SNV_OBJS := $(BUILD_DIR)/SnvPileup.o
CONFIG := $(BUILD_DIR)/build-config

.PHONY: all install clean TargetDepth SnvPileup check-htslib FORCE
all: TargetDepth SnvPileup
install: TargetDepth SnvPileup

check-htslib:
	@$(PKG_CONFIG) --atleast-version=1.17 $(HTSLIB_PC) || { \
	    echo 'HTSlib >= 1.17 and pkg-config are required. Run: bash build_htslib.sh'; \
	    exit 1; }

$(BUILD_DIR):
	mkdir -p $@

# Switching HTSlib prefixes or compiler flags must invalidate old objects.
$(CONFIG): FORCE | $(BUILD_DIR) check-htslib
	@printf '%s\n' '$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(LDFLAGS) $(LDLIBS) $(HTSLIB_CFLAGS) $(HTSLIB_LIBS)' > $@.tmp
	@cmp -s $@.tmp $@ || cp $@.tmp $@
	@rm -f $@.tmp

$(BUILD_DIR)/%.o: src/%.cpp $(CONFIG)
	$(CXX) $(CPPFLAGS) $(HTSLIB_CFLAGS) $(CXXFLAGS) -std=c++11 -pthread -MMD -MP -c $< -o $@

$(BUILD_DIR)/TargetDepth: $(OBJS) $(CONFIG)
	$(CXX) $(CXXFLAGS) -pthread $(LDFLAGS) $(OBJS) $(HTSLIB_LIBS) $(LDLIBS) -o $@

$(BUILD_DIR)/SnvPileup: $(SNV_OBJS) $(CONFIG)
	$(CXX) $(CXXFLAGS) -pthread $(LDFLAGS) $(SNV_OBJS) $(HTSLIB_LIBS) -o $@

# Always select the binary for the active build configuration.
TargetDepth: $(BUILD_DIR)/TargetDepth
	cp $< $@

SnvPileup: $(BUILD_DIR)/SnvPileup
	cp $< $@

clean:
	rm -rf $(BUILD_DIR)
	rm -f TargetDepth.o ExtractDepth.o SnvPileup

-include $(OBJS:.o=.d) $(SNV_OBJS:.o=.d)
