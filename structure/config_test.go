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
	"testing"

	"github.com/stretchr/testify/require"
)

func TestConfigValid(t *testing.T) {
	require.True(t, Config{}.Valid())
	require.True(t, NewConfig().Valid())
	require.True(t, NewConfig(WithMaxSize(MinSize), WithMaxScale(MinScale)).Valid())
	require.True(t, NewConfig(WithMaxSize(MaximumMaxSize), WithMaxScale(MaximumMaxScale)).Valid())
	require.True(t, NewConfig(WithMaxSize((MinSize+MaximumMaxSize)/2), WithMaxScale((MinScale+MaximumMaxScale)/2)).Valid())

	require.False(t, NewConfig(WithMaxSize(-1)).Valid())
	require.False(t, NewConfig(WithMaxSize(1<<20)).Valid())
	require.False(t, NewConfig(WithMaxSize(1)).Valid())

	require.False(t, NewConfig(WithMaxScale(-100)).Valid())
	require.False(t, NewConfig(WithMaxScale(100)).Valid())
}

func TestConfigOptions(t *testing.T) {
	// zero value defaults
	{
		c, err := Config{}.Validate()
		require.NoError(t, err)
		require.Equal(t, DefaultMaxSize, c.maxSize)
		require.Equal(t, DefaultMaxScale, c.maxScale)
	}

	// NewConfig() value defaults
	{
		c, err := NewConfig().Validate()
		require.NoError(t, err)
		require.Equal(t, DefaultMaxSize, c.maxSize)
		require.Equal(t, DefaultMaxScale, c.maxScale)
	}

	// options
	{
		c, err := NewConfig(WithMaxSize(100), WithMaxScale(4)).Validate()
		require.NoError(t, err)
		require.Equal(t, int32(100), c.maxSize)
		require.Equal(t, int32(4), c.maxScale)
	}
}
