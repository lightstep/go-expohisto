// Copyright The OpenTelemetry Authors
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

package structure // import "github.com/lightstep/go-expohisto/structure"

import (
	"errors"
	"fmt"
	"strings"

	"github.com/lightstep/go-expohisto/mapping/exponent"
	"github.com/lightstep/go-expohisto/mapping/logarithm"
)

// DefaultMaxSize is the default maximum number of buckets per
// positive or negative number range.  The value 160 is specified by
// OpenTelemetry--yields a maximum relative error of less than 5% for
// data with contrast 10**5 (e.g., latencies in the range 1ms to 100s).
// See the derivation here:
// https://github.com/open-telemetry/opentelemetry-specification/blob/main/specification/metrics/sdk.md#exponential-bucket-histogram-aggregation
const DefaultMaxSize int32 = 160

// MinSize is the smallest reasonable configuration, which is small
// enough to contain the entire normal floating point range at
// MinScale.
const MinSize = 2

// MaximumMaxSize is an arbitrary limit meant to limit accidental use
// of giant histograms.
const MaximumMaxSize = 16384

const DefaultMaxScale = logarithm.MaxScale
const MinScale = exponent.MinScale
const MaximumMaxScale = logarithm.MaxScale

// Config contains configuration for exponential histogram creation.
type Config struct {
	maxSize int32
	// the hasMaxScale boolean is used to apply the default value for maxScale if none has
	// been set
	hasMaxScale bool
	maxScale    int32
}

// Option is the interface that applies a configuration option.
type Option interface {
	// apply sets the Option value of a config.
	apply(Config) Config
}

// WithMaxSize sets the maximum size of each range (positive and/or
// negative) in the histogram.
func WithMaxSize(size int32) Option {
	return maxSize(size)
}

// maxSize is an option to set the maximum histogram size.
type maxSize int32

// apply implements Option.
func (ms maxSize) apply(cfg Config) Config {
	cfg.maxSize = int32(ms)
	return cfg
}

// WithMaxScale sets the maximum scale of the histogram.
func WithMaxScale(scale int32) Option {
	return maxScale(scale)
}

// maxSize is an option to set the maximum histogram size.
type maxScale int32

// apply implements Option.
func (ms maxScale) apply(cfg Config) Config {
	cfg.maxScale = int32(ms)
	cfg.hasMaxScale = true
	return cfg
}

// NewConfig returns an exponential histogram configuration with
// defaults and limits applied.
func NewConfig(opts ...Option) Config {
	var cfg Config
	for _, opt := range opts {
		cfg = opt.apply(cfg)
	}
	return cfg
}

// Validate returns true for valid configurations.
func (c Config) Valid() bool {
	_, err := c.Validate()
	return err == nil
}

// Validate returns the nearest valid Config object to the input and a
// boolean indicating whether the the input was a valid
// configurations.
func (c Config) Validate() (Config, error) {
	var errs []error

	if err := c.validateMaxSize(); err != nil {
		errs = append(errs, err)
	}
	if err := c.validateMaxScale(); err != nil {
		errs = append(errs, err)
	}

	// not using errors.Join() as that requires Go 1.20
	return c, joinErrors(errs)
}

func (c *Config) validateMaxSize() error {
	if c.maxSize == 0 {
		c.maxSize = DefaultMaxSize
	}
	if c.maxSize >= MinSize && c.maxSize <= MaximumMaxSize {
		return nil
	}
	err := fmt.Errorf("invalid histogram size: %d", c.maxSize)
	if c.maxSize < 0 {
		c.maxSize = DefaultMaxSize
	} else if c.maxSize < MinSize {
		c.maxSize = MinSize
	} else if c.maxSize > MaximumMaxSize {
		c.maxSize = MaximumMaxSize
	}

	return err
}

func (c *Config) validateMaxScale() error {
	if !c.hasMaxScale {
		c.hasMaxScale = true
		c.maxScale = DefaultMaxScale
	}
	if c.maxScale >= MinScale && c.maxScale <= MaximumMaxScale {
		return nil
	}
	err := fmt.Errorf("invalid histogram max scale: %d", c.maxScale)
	if c.maxScale < MinScale {
		c.maxScale = MinScale
	} else if c.maxScale > MaximumMaxScale {
		c.maxScale = MaximumMaxSize
	}

	return err
}

func joinErrors(errs []error) error {
	switch len(errs) {
	case 0:
		return nil
	case 1:
		return errs[0]
	default:
		errStrings := make([]string, len(errs))
		for i, err := range errs {
			errStrings[i] = err.Error()
		}
		return errors.New(strings.Join(errStrings, ", "))
	}
}
