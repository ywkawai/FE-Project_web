source "https://rubygems.org"

# The site is published by GitHub Pages, which builds it with the github-pages gem
# (its own fixed versions of Jekyll and plugins; this Gemfile is not used there).
# Using the same gem here keeps local builds identical to the published site.
#
#     bundle install
#     bundle exec jekyll serve
#
# To update to the versions currently used by GitHub Pages: bundle update github-pages
gem "github-pages", group: :jekyll_plugins

# Required to run `jekyll serve` on Ruby 3.x
gem "webrick", "~> 1.7"

# Windows and JRuby does not include zoneinfo files
platforms :mingw, :x64_mingw, :mswin, :jruby do
  gem "tzinfo", ">= 1", "< 3"
  gem "tzinfo-data"
end
